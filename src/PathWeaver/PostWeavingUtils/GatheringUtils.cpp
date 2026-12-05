/*
 * GatheringUtils.cpp
 *
 *  Created on: Jan 23, 2021
 *      Author: nick
 */



#include "GatheringUtils.hpp"

namespace njhseq {

SeqGatheringFromPathWeaver::gatherSeqsAndSortByTargetRes SeqGatheringFromPathWeaver::gatherSeqsAndSortByTarget(const gatherSeqsAndSortByTargetPars & pars){
		gatherSeqsAndSortByTargetRes ret;


		//each thread buffers sequences and spools them to a temporary file per target so all the sequences are never held in memory at once,
		//the target files are then put together in target order into pars.allSeqFnp
		struct TargetSpool {
			std::mutex mut_;
			bfs::path fnp_;
			uint32_t count_{0};
			std::string firstName_;
		};
		std::unordered_map<std::string, std::unique_ptr<TargetSpool>> spools;
		std::mutex spoolsMut;
		auto spoolDir = njh::files::make_path(pars.allSeqFnp.parent_path(), pars.allSeqFnp.filename().string() + "_spoolByTarget");
		if (bfs::exists(spoolDir)) {
			bfs::remove_all(spoolDir);
		}
		bfs::create_directories(spoolDir);
		auto spoolSeqs = [&spools, &spoolsMut, &spoolDir](const std::string & target, const std::vector<std::shared_ptr<seqInfo>> & seqs) {
			if (seqs.empty()) {
				return;
			}
			std::stringstream text;
			for (const auto & seq : seqs) {
				seq->outPutSeq(text);
			}
			TargetSpool * spool = nullptr;
			{
				std::lock_guard<std::mutex> lock(spoolsMut);
				auto search = spools.find(target);
				if (spools.end() == search) {
					auto added = std::make_unique<TargetSpool>();
					added->fnp_ = njh::files::make_path(spoolDir, std::to_string(spools.size()) + ".fasta");
					search = spools.emplace(target, std::move(added)).first;
				}
				spool = search->second.get();
			}
			std::lock_guard<std::mutex> lock(spool->mut_);
			if (0 == spool->count_) {
				spool->firstName_ = seqs.front()->name_;
			}
			std::ofstream out(spool->fnp_.string(), std::ios::app);
			out << text.str();
			out.close();
			//a failed write would make the target's sequence offsets wrong, so stop instead
			if (!out) {
				std::stringstream ss;
				ss << __PRETTY_FUNCTION__ << ", error " << "couldn't write sequences for " << target << " to " << spool->fnp_ << "\n";
				throw std::runtime_error { ss.str() };
			}
			spool->count_ += seqs.size();
		};
		//how much sequence text a thread holds before spooling
		const uint64_t spoolBufferBytes = 32 * 1024 * 1024;

		njh::concurrent::LockableVec<bfs::path> inputDirQueue(pars.directories);
		std::mutex allSeqsByTargetMut;
		//std::cout << __FILE__ << " " << __LINE__ << std::endl;
		MultiSeqIO partialOutputWriter;
		partialOutputWriter.addReader("allPartialSeqs", SeqIOOptions::genFastaOutGz(pars.allPartialSeqFnp));
		partialOutputWriter.openOut("allPartialSeqs");
		uint64_t maxLen = 500;
		for(const auto & trimSeqsPerTarget : pars.trimSeqs){
			readVec::getMaxLength(trimSeqsPerTarget.second, maxLen);
		}
		//std::cout << __FILE__ << " " << __LINE__ << std::endl;

		maxLen *= 1.5;
		aligner baseAligner(maxLen, gapScoringParameters(5,1,0,0,0,0), substituteMatrix::createDegenScoreMatrixCaseInsensitive(2,-2));
		concurrent::AlignerPool alnPool(baseAligner, corePars_.numThreads);
		alnPool.initAligners();
		//std::cout << __FILE__ << " " << __LINE__ << std::endl;

		std::function<void()> collectSeqs = [&inputDirQueue,
																				 &spoolSeqs,
																				 &spoolBufferBytes,
																				 &allSeqsByTargetMut,
																				 &alnPool,
																				 &partialOutputWriter,
																				 &pars,&ret,this](){
			bfs::path inputDir;
			VecStr currentMissingDirectoriesOutput;
			VecStr currentMissingSamplesOutput;
			std::unordered_map<std::string, std::vector<std::shared_ptr<seqInfo>>> currentAllSeqsByTarget;
			uint64_t currentBufferedBytes = 0;
			auto spoolCurrent = [&currentAllSeqsByTarget, &currentBufferedBytes, &spoolSeqs]() {
				for (const auto & tarSeqs : currentAllSeqsByTarget) {
					spoolSeqs(tarSeqs.first, tarSeqs.second);
				}
				currentAllSeqsByTarget.clear();
				currentBufferedBytes = 0;
			};
			std::unordered_set<std::string> currentAllSamples;
			//ret.allMetaFields is shared by all threads, so the fields are collected per thread and added under the lock at the end
			std::set<std::string> currentAllMetaFields;
			auto currentAligner = alnPool.popAligner();
			//std::cout << __FILE__ << " " << __LINE__ << std::endl;
			while(inputDirQueue.getVal(inputDir)){
				//std::cout << "inputDir:" << inputDir << std::endl;
				//std::cout << __FILE__ << " " << __LINE__ << std::endl;


				std::unordered_map<std::string, bool> isReverseStrand;
				auto basInfoFnp = njh::files::make_path(inputDir, "final", "basicInfoPerRegion.tab.txt");
				if(!pars.reOrientingRegion_.empty() && bfs::exists(basInfoFnp)) {
					//this won't work for regions with the same name but different coords when we do multie region pulling
					//bed convention, a header isn't required: name is column 4 and strand column 6, keyed by name since that's what the sequences are looked up by
					TableReader basicReader(TableIOOpts::genTabFileIn(basInfoFnp));
					basicReader.doNotCheckRowSizes = true;
					VecStr row;
					while(basicReader.getNextRow(row)) {
						if(row.size() < 6 || njh::beginsWith(row[0], "#")){
							continue;
						}
						//renamed the same way as the target names the sequences are looked up by
						auto name = row[3];
						for(const auto & rename : corePars_.chromRenamingKey) {
							if(name.find(rename.first) != std::string::npos) {
								name = njh::replaceString(name, rename.first, rename.second);
								break;
							}
						}
						isReverseStrand[name] = '-' == row[5].front();
					}
				}

				auto finalSeqFnp = njh::files::make_path(inputDir,"final", "allFinal.fasta");
				auto coiPerBedLocationFnp = njh::files::make_path(inputDir,"final", "basicInfoPerRegion.tab.txt");
				//std::cout << __FILE__ << " " << __LINE__ << std::endl;
				if(bfs::exists(coiPerBedLocationFnp)){
					std::unordered_map<std::string, uint32_t> readTotals;
					TableReader readTab(TableIOOpts::genTabFileIn(coiPerBedLocationFnp,true));
					readTab.doNotCheckRowSizes = true;
					VecStr row;
					// uint32_t usedTotal = 0;
					std::set<std::string> samplesInFile;
					while(readTab.getNextRow(row)){
						samplesInFile.emplace(row[readTab.header_.getColPos("sample")]);
						if("NA" != row[readTab.header_.getColPos("readTotal")]){
							//rename if there is a renaming key
							if(!corePars_.chromRenamingKey.empty()) {
								auto name = row[readTab.header_.getColPos("name")];
								bool modified = false;
								for(const auto & rename : corePars_.chromRenamingKey) {
									if(name.find(rename.first) != std::string::npos) {
										modified = true;
										name = njh::replaceString(name, rename.first, rename.second);
										break;
									}
								}
								if(modified) {
									row[readTab.header_.getColPos("name")] = name;
								}
							}
							if(!pars.targets.empty() && !njh::in(row[readTab.header_.getColPos("name")], pars.targets)){
								continue;
							}
							if(!pars.excludeTargets.empty() && njh::in(row[readTab.header_.getColPos("name")], pars.excludeTargets)){
								continue;
							}
							// if("true" == row[readTab.header_.getColPos("success")]){
							// 	usedTotal+= njh::StrToNumConverter::stoToNum<uint32_t>(row[readTab.header_.getColPos("readTotalUsed")]);
							// }
							readTotals[row[readTab.header_.getColPos("name")]] = njh::StrToNumConverter::stoToNum<uint32_t>(row[readTab.header_.getColPos("readTotal")]);
						}
					}

					std::unordered_map<std::string, std::vector<std::shared_ptr<seqInfo>>> seqsByTarget;
					std::set<std::string> samplesInPrcoessFiles;
					uint32_t seqsAdded = 0;
					if(bfs::exists(finalSeqFnp) && 0 != bfs::file_size(finalSeqFnp)){
						auto inputOpts = SeqIOOptions::genFastaIn(finalSeqFnp);
						inputOpts.processed_ = true;
						SeqInput reader(inputOpts);
						reader.openIn();
						seqInfo seq;
						while(reader.readNextRead(seq)){
//								std::cout << seq.name_ << std::endl;
							MetaDataInName seqMeta(seq.name_);
							if(!corePars_.chromRenamingKey.empty() && seqMeta.containsMeta("regionCoords")) {
								auto regionCoords = seqMeta.getMeta("regionCoords");
								bool modified = false;
								for(const auto & rename : corePars_.chromRenamingKey) {
									if(regionCoords.find(rename.first) != std::string::npos) {
										modified = true;
										regionCoords = njh::replaceString(regionCoords, rename.first, rename.second);
										break;
									}
								}
								if(modified) {
									seqMeta.addMeta("regionCoords", regionCoords,true);
									seqMeta.resetMetaInName(seq.name_);
								}
							}
							if(!corePars_.chromRenamingKey.empty() && seqMeta.containsMeta("regionUID")) {
								auto regionCoords = seqMeta.getMeta("regionUID");
								bool modified = false;
								for(const auto & rename : corePars_.chromRenamingKey) {
									if(regionCoords.find(rename.first) != std::string::npos) {
										modified = true;
										regionCoords = njh::replaceString(regionCoords, rename.first, rename.second);
										break;
									}
								}
								if(modified) {
									seqMeta.addMeta("regionUID", regionCoords,true);
									seqMeta.resetMetaInName(seq.name_);
								}
							}
							auto rawTarName = seqMeta.getMeta(corePars_.targetField);
							if(!pars.targets.empty() && !njh::in(rawTarName, pars.targets)){
								continue;
							}
							if(!pars.excludeTargets.empty() && njh::in(rawTarName, pars.excludeTargets)){
								continue;
							}

							if(nullptr != corePars_.meta){
								auto sampleName = seqMeta.getMeta(corePars_.sampleField);
								auto newMeta = corePars_.meta->getMetaForSample(sampleName, njh::getVecOfMapKeys(corePars_.meta->groupData_));
								//newMeta.addMeta("sample", sampleName);
								seqMeta.addMeta(newMeta, true);
								seqMeta.resetMetaInName(seq.name_);
							}
							uint32_t count = 0;
							if("reads" == corePars_.countField){
								count += static_cast<uint32_t>(std::round(seq.cnt_));
							}else{
								count += static_cast<uint32_t>(std::round(seqMeta.getMeta<double>(corePars_.countField)));
							}
							if(0 == count){
								continue;
							}
							// auto tarName = njh::replaceString(rawTarName, ".", "-");
							const auto& tarName = rawTarName;
							if(njh::in(rawTarName, pars.reOrientingRegion_) && pars.reOrientingRegion_.at(rawTarName)->reverseSrand_ != isReverseStrand[rawTarName]) {
								seq.reverseComplementRead(false,true);
							}
							//targetKey[tarName] = rawTarName;
							if(njh::in(rawTarName,pars.trimSeqs)){
								readVecTrimmer::trimSeqToRefByGlobalAln(seq,pars.trimSeqs.at(rawTarName), *currentAligner);
							}
							if(len(seq) >= pars.minInputSeqLen){
								seqsByTarget[tarName].emplace_back(std::make_shared<seqInfo>(seq));
								samplesInPrcoessFiles.emplace(seqMeta.getMeta(corePars_.sampleField));
								++seqsAdded;
							}
						}
					}
					//std::cout << __FILE__ << " " << __LINE__ << std::endl;

					// {
					if(pars.addPartial){
						auto partialSeqFnp = njh::files::make_path(inputDir,"partial", "allPartial.fasta");

						if(bfs::exists(partialSeqFnp) && 0 != bfs::file_size(partialSeqFnp)){
							auto inputOpts = SeqIOOptions::genFastaIn(partialSeqFnp);
							inputOpts.processed_ = true;
							SeqInput reader(inputOpts);
							reader.openIn();
							seqInfo seq;

							while(reader.readNextRead(seq)){
								MetaDataInName seqMeta(seq.name_);
								if(!corePars_.chromRenamingKey.empty() && seqMeta.containsMeta("regionCoords")) {
									auto regionCoords = seqMeta.getMeta("regionCoords");
									bool modified = false;
									for(const auto & rename : corePars_.chromRenamingKey) {
										if(regionCoords.find(rename.first) != std::string::npos) {
											modified = true;
											regionCoords = njh::replaceString(regionCoords, rename.first, rename.second);
											break;
										}
									}
									if(modified) {
										seqMeta.addMeta("regionCoords", regionCoords,true);
										seqMeta.resetMetaInName(seq.name_);
									}
								}
								if(!corePars_.chromRenamingKey.empty() && seqMeta.containsMeta("regionUID")) {
									auto regionCoords = seqMeta.getMeta("regionUID");
									bool modified = false;
									for(const auto & rename : corePars_.chromRenamingKey) {
										if(regionCoords.find(rename.first) != std::string::npos) {
											modified = true;
											regionCoords = njh::replaceString(regionCoords, rename.first, rename.second);
											break;
										}
									}
									if(modified) {
										seqMeta.addMeta("regionUID", regionCoords,true);
										seqMeta.resetMetaInName(seq.name_);
									}
								}
								auto rawTarName = seqMeta.getMeta(corePars_.targetField);
								if(!pars.targets.empty() && !njh::in(rawTarName, pars.targets)){
									continue;
								}
								if(!pars.excludeTargets.empty() && njh::in(rawTarName, pars.excludeTargets)){
									continue;
								}
								//auto tarName = njh::replaceString(rawTarName, ".", "-");
								const auto& tarName = rawTarName;
								//targetKey[tarName] = rawTarName;
								//add in meta from sample meta if it's been loaded
								if(nullptr != corePars_.meta){
									auto sampleName = seqMeta.getMeta(corePars_.sampleField);
									auto newMeta = corePars_.meta->getMetaForSample(sampleName, njh::getVecOfMapKeys(corePars_.meta->groupData_));
									//newMeta.addMeta("sample", sampleName);
									seqMeta.addMeta(newMeta, true);
									seqMeta.resetMetaInName(seq.name_);
								}
								if(pars.addPartial && seqMeta.containsMeta("trimStatus") && "true" == seqMeta.getMeta("trimStatus")){
									//add count info
									uint32_t count = 0;
									if ("reads" == corePars_.countField) {
										count += static_cast<uint32_t>(std::round(seq.cnt_));
									} else {
										count += static_cast<uint32_t>(std::round(seqMeta.getMeta<double>(corePars_.countField)));
									}
									if(0 == count){
										continue;
									}
									if(njh::in(rawTarName, pars.reOrientingRegion_) && pars.reOrientingRegion_.at(rawTarName)->reverseSrand_ != isReverseStrand[rawTarName]) {
										seq.reverseComplementRead(false,true);
									}
									if(njh::in(rawTarName,pars.trimSeqs)){
										readVecTrimmer::trimSeqToRefByGlobalAln(seq,pars.trimSeqs.at(rawTarName), *currentAligner);
									}
									if(len(seq) >= pars.minInputSeqLen){
										seqsByTarget[tarName].emplace_back(std::make_shared<seqInfo>(seq));
										samplesInPrcoessFiles.emplace(seqMeta.getMeta(corePars_.sampleField));
										++seqsAdded;
									}
								} else {
									partialOutputWriter.write("allPartialSeqs", seq);
								}
							}
						}
					}

					//std::cout << __FILE__ << " " << __LINE__ << std::endl;


					//if(readTotals.empty() || 0 == usedTotal ){
					if(0 == seqsAdded){
						//std::cout << __FILE__ << " " << __LINE__ << std::endl;
						currentMissingDirectoriesOutput.emplace_back(inputDir.string());
						njh::addConToVec(currentMissingSamplesOutput, samplesInFile);
					}else{
						//std::cout << __FILE__ << " " << __LINE__ << std::endl;
						if(1 != samplesInPrcoessFiles.size()){
							std::stringstream ss;
							ss << __PRETTY_FUNCTION__ << ", error " << " found more than 1 sample name in " << inputDir << ", found: " << njh::conToStr(samplesInPrcoessFiles, ",")<< "\n";
							throw std::runtime_error{ss.str()};
						}
						//std::cout << __FILE__ << " " << __LINE__ << std::endl;
						currentAllSamples.insert(samplesInPrcoessFiles.begin(), samplesInPrcoessFiles.end());
						for( auto & tar : seqsByTarget){
							double totalOfCountField = 0;
							for(const auto & seq : tar.second){
								MetaDataInName seqMeta(seq->name_);
								if("reads" == corePars_.countField){
									totalOfCountField += seq->cnt_;
								}else{
									totalOfCountField += seqMeta.getMeta<double>(corePars_.countField);
								}
							}
							//std::cout << __FILE__ << " " << __LINE__ << std::endl;
							std::vector<std::shared_ptr<seqInfo>> tarSeqs;
							for(auto & seq : tar.second){
								MetaDataInName seqMeta(seq->name_);
								double count = 0;
								if("reads" == corePars_.countField){
									count = seq->cnt_;
								}else{
									count = seqMeta.getMeta<double>(corePars_.countField);
								}
								njh::addVecToSet(getVectorOfMapKeys(seqMeta.meta_), currentAllMetaFields);
								seq->cnt_ = round((count/totalOfCountField) * readTotals[seqMeta.getMeta(corePars_.targetField)]);
								seq->frac_ = count/totalOfCountField;
								seq->updateName();
								tarSeqs.emplace_back(seq);
							}
							//std::cout << __FILE__ << " " << __LINE__ << std::endl;
//							if(njh::in(tar.first, VecStr{"Pf3D7_13_v3-2842076-2842151__var-0", "Pf3D7_13_v3-2842076-2842151.var-0"})){
//								std::cout << __FILE__ << " " << __LINE__ << std::endl;
//								std::cout << "target: " << tar.first << std::endl;
//								std::cout << "tarSeqs.size(): " << tarSeqs.size() << std::endl;
//							}
							for (const auto & seq : tarSeqs) {
								currentBufferedBytes += seq->name_.size() + seq->seq_.size() + 3;
							}
							addOtherVec(currentAllSeqsByTarget[tar.first], tarSeqs);
							//std::cout << __FILE__ << " " << __LINE__ << std::endl;

						}
						//std::cout << __FILE__ << " " << __LINE__ << std::endl;
					}
					//std::cout << __FILE__ << " " << __LINE__ << std::endl;
				} else {
					//std::cout << __FILE__ << " " << __LINE__ << std::endl;
					currentMissingDirectoriesOutput.emplace_back(inputDir.string());
					//std::cout << __FILE__ << " " << __LINE__ << std::endl;
				}
//				std::cout << "inputDir:" << inputDir << std::endl;
				//std::cout << __FILE__ << " " << __LINE__ << std::endl;
				if (currentBufferedBytes > spoolBufferBytes) {
					spoolCurrent();
				}
			}
			//std::cout << __FILE__ << " " << __LINE__ << std::endl;
			spoolCurrent();
			{
				std::lock_guard<std::mutex> lock(allSeqsByTargetMut);
				njh::addVecToSet(currentMissingDirectoriesOutput, ret.missingOutput);
				ret.allSamples.insert(currentAllSamples.begin(), currentAllSamples.end());
				ret.allMetaFields.insert(currentAllMetaFields.begin(), currentAllMetaFields.end());
			}
			//std::cout << __FILE__ << " " << __LINE__ << std::endl;
		};
		//std::cout << __FILE__ << " " << __LINE__ << std::endl;
		njh::concurrent::runVoidFunctionThreaded(collectSeqs, corePars_.numThreads);
		//std::cout << __FILE__ << " " << __LINE__ << std::endl;

		{
			auto allSeqOpts = SeqIOOptions::genFastaOut(pars.allSeqFnp);
			allSeqOpts.out_.overWriteFile_ = corePars_.overWrite;
			{
				OutputStream writer(allSeqOpts.out_);
				uint32_t seqCounts = 0;
				auto targetKeys = getVectorOfMapKeys(spools);
				njh::sort(targetKeys);

				for(const auto & target : targetKeys){
					const auto & spool = *spools.at(target);
					ret.targetKeyNewToOld[target] = MetaDataInName(spool.firstName_).getMeta(corePars_.targetField);
					ret.targetKeyOldToNew[MetaDataInName(spool.firstName_).getMeta(corePars_.targetField)] = target;

					ret.seqsLocations[target] = std::make_pair(seqCounts, spool.count_);
					std::ifstream spoolIn(spool.fnp_.string(), std::ios::binary);
					if (!spoolIn) {
						std::stringstream ss;
						ss << __PRETTY_FUNCTION__ << ", error " << "couldn't open spooled sequences for " << target << " at " << spool.fnp_ << "\n";
						throw std::runtime_error { ss.str() };
					}
					writer << spoolIn.rdbuf();
					seqCounts += spool.count_;
				}
				writer.flush();
				if (!writer) {
					std::stringstream ss;
					ss << __PRETTY_FUNCTION__ << ", error " << "couldn't write all sequences to " << allSeqOpts.out_.outName() << "\n";
					throw std::runtime_error { ss.str() };
				}
			}
			bfs::remove_all(spoolDir);
			ret.allSeqFnp = allSeqOpts.out_.outName();
		}
		//std::cout << __FILE__ << " " << __LINE__ << std::endl;

		//build the index once here, before threads read the file with it (they would each rebuild one that's missing or out of date)
		SeqInput::ensureIndexIsCurrent(SeqIOOptions::genFastaIn(ret.allSeqFnp));
		//std::cout << __FILE__ << " " << __LINE__ << std::endl;


		return ret;
	}


SeqGatheringFromPathWeaver::processedGatherSeqsMetaRes SeqGatheringFromPathWeaver::processedGatherSeqsMeta(
		const processedGatherSeqsMetaPars & pars,
		const gatherSeqsAndSortByTargetRes & gatheredRes){
	processedGatherSeqsMetaRes ret;
	if (!gatheredRes.allMetaFields.empty() &&
			njh::in("ExperimentSample", gatheredRes.allMetaFields)
			&& njh::in("BiologicalSample", gatheredRes.allMetaFields)
			&& njh::in("sample", gatheredRes.allMetaFields)) {
		auto tarKeys = getVectorOfMapKeys(gatheredRes.seqsLocations);
		njh::sort(tarKeys);
		njh::concurrent::LockableQueue<std::string> tarKeysQueue(tarKeys);
		std::mutex allSamplesMut;
		auto processAllSeqFnp = njh::files::prependFileBasename(gatheredRes.allSeqFnp, "processed_");
		ret.allSeqFnp = processAllSeqFnp;
		uint32_t seqCount = 0;
		auto allSeqOpts = SeqIOOptions::genFastaOut(ret.allSeqFnp);
		SeqOutput writer(allSeqOpts);
		writer.openOut();
		auto seqInputOpts = SeqIOOptions::genFastaIn(gatheredRes.allSeqFnp);
		std::function<void()> filterBasedOnMeta = [&tarKeysQueue,
																							 &pars, &gatheredRes,&ret,
																							 &writer,&seqCount,
																							 &allSamplesMut,&seqInputOpts,
																							 this](){
			SeqInput reader(seqInputOpts);

			std::string tarKey;
			std::set<std::string> currentAllSamples;
			std::unordered_map<std::string,std::unordered_map<std::string, VecStr>> currentFailedToCombine;
			while(tarKeysQueue.getVal(tarKey)){
				auto targetSeqs = reader.getReads<seqInfo>(gatheredRes.seqsLocations.at(tarKey).first, gatheredRes.seqsLocations.at(tarKey).second);

				std::vector<uint32_t> allSeqsPositions(targetSeqs.size());
				njh::iota<uint32_t>(allSeqsPositions, 0);
				for(const auto & metaField : VecStr{"ExperimentSample", "BiologicalSample"}){
					MetaFieldSeqFilterer::MetaFieldSeqFiltererPars filterPars;
					filterPars.tieBreakerPreferenceField_ = "PreferredSample";
					filterPars.groupingMetaField_ = corePars_.sampleField;
					filterPars.filteringMetaField_ = metaField;
					filterPars.keepCommonSeqsWhenFiltering_ = pars.keepCommonSeqsWhenFiltering;
					MetaFieldSeqFilterer metaFilterer(filterPars);
					auto res = metaFilterer.filterSeqs(targetSeqs, allSeqsPositions);
					allSeqsPositions = res.filteredAllSeqs;
					if(!res.failedGroups.empty()){
						currentFailedToCombine[tarKey][metaField] = res.failedGroups;
					}
				}
				for(const auto & filtPos : allSeqsPositions){
					MetaDataInName meta(targetSeqs[filtPos].name_);
					meta.removeMeta("ExperimentSample");
					meta.removeMeta(corePars_.sampleField);
					auto sampleName = meta.getMeta("BiologicalSample");
					meta.addMeta("sample", sampleName);
					currentAllSamples.emplace(sampleName);
					meta.removeMeta("BiologicalSample");
					meta.resetMetaInName(targetSeqs[filtPos].name_);
				}
				{
					std::lock_guard<std::mutex> lock(allSamplesMut);
					ret.seqsLocations[tarKey] = std::make_pair(seqCount, allSeqsPositions.size());
					for(const auto & filtPos : allSeqsPositions){
						writer.write(targetSeqs[filtPos]);
					}
					//ret.targetKey[tarKey] = MetaDataInName(targetSeqs.front().name_).getMeta(corePars_.targetField);
					seqCount += allSeqsPositions.size();
				}
			}
			{
				std::lock_guard<std::mutex> lock(allSamplesMut);
				ret.allSamples.insert(currentAllSamples.begin(), currentAllSamples.end());
				for(const auto & tar : currentFailedToCombine){
					ret.failedToCombine[tar.first] = tar.second;
				}
			}
		};

		njh::concurrent::runVoidFunctionThreaded(filterBasedOnMeta, corePars_.numThreads);

		writer.closeOut();
		//build the index once here, before threads read the file with it (they would each rebuild one that's missing or out of date)
		SeqInput::ensureIndexIsCurrent(SeqIOOptions::genFastaIn(ret.allSeqFnp));

	} else {
		ret.seqsLocations = gatheredRes.seqsLocations;
		ret.allSeqFnp = gatheredRes.allSeqFnp;
		ret.allSamples = gatheredRes.allSamples;
	}
	if (!gatheredRes.allMetaFields.empty() &&
			njh::in("ExperimentSample", gatheredRes.allMetaFields)
			&& njh::in("BiologicalSample", gatheredRes.allMetaFields)
			&& njh::in("sample", gatheredRes.allMetaFields)) {
		//redo the meta
		table metaTab(corePars_.meta->groupingsFile_, "\t", true);
		const auto inputMetaColumns = metaTab.columnNames_;
		metaTab.deleteColumn("ExperimentSample");
		metaTab.deleteColumn("sample");
		auto bioSampColumnPos = getPositionsOfTarget(metaTab.columnNames_, "BiologicalSample");
		metaTab.columnNames_[bioSampColumnPos.front()] = "sample";
		metaTab.setColNamePositions();

		if(njh::in(std::string("PreferredSample"), metaTab.columnNames_)){
			auto nonPreferredSamples = metaTab.extractByComp("PreferredSample", [](const auto & val){return "FALSE" == val;});
			metaTab = metaTab.extractByComp("PreferredSample", [](const auto & val){return "TRUE" == val;});
			metaTab.deleteColumn("PreferredSample");
			metaTab.setColNamePositions();
			nonPreferredSamples.deleteColumn("PreferredSample");
			nonPreferredSamples = nonPreferredSamples.getUniqueRows();
			nonPreferredSamples.setColNamePositions();

			auto allInputBiologicalSamples = metaTab.getColumnLevels("sample");
			std::unordered_map<std::string, uint32_t> countsOfSampleMissingFromMeta;
			for(const auto & row : nonPreferredSamples){
				if(!njh::in(row[nonPreferredSamples.getColPos("sample")], allInputBiologicalSamples)){
					++countsOfSampleMissingFromMeta[row[nonPreferredSamples.getColPos("sample")]];
				}
			}
			VecStr samplesWithMultipleInputs;
			for(const auto & count : countsOfSampleMissingFromMeta){
				if(count.second > 1){
					samplesWithMultipleInputs.emplace_back(count.first);
				} //createSharedPathwaysFromRefSeqs
			}
			if(!samplesWithMultipleInputs.empty()){
				std::stringstream ss;
				ss << __PRETTY_FUNCTION__ << ", error " << " the following samples have multiple entries: " << njh::conToStr(samplesWithMultipleInputs, ",")<< "\n";
				throw std::runtime_error{ss.str()};
			}
			for(const auto & row : nonPreferredSamples){
				if(!njh::in(row[nonPreferredSamples.getColPos("sample")], allInputBiologicalSamples)){
					metaTab.addRow(row);
				}
			}
		}
		metaTab = metaTab.getUniqueRows();
		//add in missing samples that had no preferred sample
		OutputStream metaOut(pars.outMetaFnp);
		metaTab.outPutContents(metaOut, "\t");
	}else{
		if(nullptr != corePars_.meta && "" != corePars_.meta->groupingsFile_){
			bfs::copy_file(corePars_.meta->groupingsFile_, pars.outMetaFnp);
		}
	}
	return ret;
};

}  // namespace njhseq

