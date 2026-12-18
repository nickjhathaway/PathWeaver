/*
 * WeaverRunner_pathFinders_BamExtractPathawaysFromRegion.cpp
 *
 *  Created on: May 20, 2018
 *      Author: nick
 */
 // PathWeaver - A library for running local haplotype assembly
 // Copyright (C) 2012-2020 Nicholas Hathaway <nickjhathaway@gmail.com>,
 //
 // This file is part of PathWeaver.
 //
 // PathWeaver is free software: you can redistribute it and/or modify
 // it under the terms of the GNU General Public License as published by
 // the Free Software Foundation, either version 3 of the License, or
 // (at your option) any later version.
 //
 // PathWeaver is distributed in the hope that it will be useful,
 // but WITHOUT ANY WARRANTY; without even the implied warranty of
 // MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 // GNU General Public License for more details.
 //
 // You should have received a copy of the GNU General Public License
 // along with PathWeaver.  If not, see <http://www.gnu.org/licenses/>.
 //
 //

#include "WeaverRunner.hpp"

#include <njhseq/BamUtils.h>
#include <njhseq/objects/BioDataObject.h>
#include <njhseq/GenomeUtils.h>

#include <njhcpp/concurrency/LockableJsonLog.hpp>
#include <njhseq/concurrency/pools/BamReaderPool.hpp>

#include <njhseq/objects/seqContainers.h>
#include <njhseq/objects/seqObjects/Clusters/cluster.hpp>

#include "PathWeaver/objects/bam/RegionInvestigatorInBam.hpp"
#include "PathWeaver/objects/Meta/CountryMetaData.hpp"
#include "PathWeaver/seqToolsUtils/HaplotypeLocator.hpp"
#include "PathWeaver/PathFinding.h"
#include "PathWeaver/PathFinding/LongContigVariants.hpp"

#include <fcntl.h>
#include <unistd.h>


namespace njhseq {

namespace {

/**@brief Ask the system to drop its cached copy of a file so the next read comes from the disk or server
 */
void dropCachedFile(const bfs::path & fnp) {
#if defined(__linux__)
	const int fd = ::open(fnp.c_str(), O_RDONLY | O_CLOEXEC);
	if (fd >= 0) {
		::posix_fadvise(fd, 0, 0, POSIX_FADV_DONTNEED);
		::close(fd);
	}
#else
	(void) fnp;
#endif
}

}  // namespace




int WeaverRunner::BamExtractPathwaysFromRegion(
		const njh::progutils::CmdArgs & inputCommands) {
	std::string chromKey;

	BamRegionInvestigator::BamRegionInvestigatorPars brInvestPars;

	BamRegionInvestigator::BamCountSpecficRegionsPars spanningReadsPar;
	BioCmdsUtils::LastZPars lzPars;
	lzPars.identity = 80;

	HaploPathFinder::ExtractParams masterPars;
	bfs::path bedFile = "";
	bfs::path outputDir;
	bfs::path refDir = "";

	bool keepRawCoverageFile = false;
	bool keepTemporaryFiles = false;
	bool writeOutBaseCoveragePerSeq = false;
	bool reDetermineReadCounts = false;
	bool doNotAutoReDetermineReadCounts = false;

	bool filterOnBaseCoverage = false;
	double baseCoverageCutOff = 10;


	bool ignoreFailedTrim = false;

	bool expandEndRegions = false;
	uint32_t expandRegionBy = 25;


	bool noTrim = false;
	bool force_chrom_renaming = false;
	uint32_t subNumThreads = 1;

	seqSetUp setUp(inputCommands);
	setUp.processVerbose();
	setUp.processDebug();
	masterPars.pFinderPars_.autoDetermineKCuts = true;
	setUp.setOption(noTrim, "--noTrim", "No trimming");
	setUp.setOption(subNumThreads, "--subNumThreads",
			"Sub Num Threads for each region, total number of threads will be --numThreads * --subNumThreads, e.g. total =100 for --numThreads 10 --subNumThreads 10");
	setUp.setOption(chromKey, "--chromKey", "renaming chromosome key table, no named column file with first column being old name and second column being new name, or comma separated key:value");
	setUp.setOption(force_chrom_renaming, "--force_chrom_renaming", "when renmaing chromosomes, by default will only rename if the new key is in bam header, this forces the renaming key no matter what");



	//optimization opts
	masterPars.pFinderPars_.setOptimizationParameters(setUp);

	//pair stitching parameters
	masterPars.pFinderPars_.reOrientPairsForStitching = true;
	masterPars.pFinderPars_.setStitchParameters(setUp);

	//group info
	masterPars.pFinderPars_.setAddingGroupInfoOpts(setUp);

	//possible and major haplotypes
	masterPars.pFinderPars_.setPossibleHapsOpts(setUp);

	//pre-process
	//tandem repeat
	masterPars.pFinderPars_.setTandemRepeatHandlingOptions(setUp);
	masterPars.pFinderPars_.setLongRepeatOptions(setUp);
	//duplicate seqs handling
	masterPars.pFinderPars_.removeDuplicatedSequences_ = false;
	masterPars.pFinderPars_.setDuplicatedSeqHandlingOpts(setUp);

	//quality trimming and filtering
	masterPars.pFinderPars_.setQualityTrimAndFiltOpts(setUp);

	//graph options
	//splitting
	masterPars.pFinderPars_.splitEndsOnce_ = true;
	masterPars.pFinderPars_.setFurtherSplittingOpts(setUp);
	//processing nodes, onebase indel nodes, remove headless and tailless nodes
	masterPars.pFinderPars_.setNodeProcessingOpts(setUp);

	//genome options
	bool needGenome = true;
	masterPars.setGenomeOpts(setUp, needGenome);
	//run modes
	masterPars.pFinderPars_.setRunningOpts(setUp);
	//outliers
	masterPars.pFinderPars_.setOutlierRemovalOptions(setUp);

	//post processing of collapsing contigs;
	masterPars.pFinderPars_.setPostProcessContigHandlingOpts(setUp);

	//recuritment
	masterPars.bamExtractPars_.keepMarkedDuplicate_ = false;
	masterPars.bamExtractPars_.filterOffLowEntropyOrphansRecruits_ = false;
	//masterPars.bamExtractPars_.softClipPercentageCutOff_ = 0.30;
	masterPars.bamExtractPars_.softClipPercentageCutOff_ = 1.00;
	masterPars.bamExtractPars_.removeImproperPairs_ = true;
	masterPars.bamExtractPars_.keepImproperMateUnmapped_ = true;
	masterPars.bamExtractPars_.removeInverseOrphans_ = true;
	masterPars.setBamExtractOpts(setUp);


	//adding meta to the final seqs
	setUp.setOption(masterPars.metaDataFnp, "--metaDataFnp", "Name of the meta data fnp");

	bool doNotExapndRegions = false;
	setUp.setOption(doNotExapndRegions, "--doNotExapndRegions", "Do Not Expand Ends");
	expandEndRegions = !doNotExapndRegions;
	setUp.setOption(expandRegionBy,   "--expandRegionBy", "Expand Region By this length for the inital pull down");

	//// Specific for here
	bool dontAddSeqOfSingleHeadAndTailSeqs = false;
	setUp.setOption(dontAddSeqOfSingleHeadAndTailSeqs, "--doNotAddHeadAndTailSeqs", "Don't Add Head And Tail sequences when creating output nodes");
	masterPars.pFinderPars_.addSeqOfSingleHeadAndTailSeqs_ = !dontAddSeqOfSingleHeadAndTailSeqs;

	setUp.setOption(ignoreFailedTrim, "--ignoreFailedTrim", "Keep going with the sequences that span the region when some don't, instead of sending the whole region to partial/; the ones that don't span are written to partial/");
	bool doNotReEstimateCoverageWithAllContigs = false;
	setUp.setOption(doNotReEstimateCoverageWithAllContigs, "--doNotReEstimateCoverageWithAllContigs", "By default, when re-estimating coverage by mapping reads back, reads are mapped to every contig of a region including ones that don't span it, and those are kept (with --ignoreFailedTrim spanning contigs go to final/ and the rest to partial/, without it a region with any non-spanning contig goes to partial/); this turns that off, so with --ignoreFailedTrim the non-spanning contigs are set aside before the final processing and written to partial/ as they are");
	const bool reEstimateCoverageWithAllContigs = !doNotReEstimateCoverageWithAllContigs;

	setUp.setOption(masterPars.pFinderPars_.trimToCircularGenome, "--trimToCircularGenome", "Trim contigs to the reference assuming ref is circular: a contig whose ends repeat (a closed circle) is rotated to start where the reference does, ends that don't repeat are never joined. Use with --keepCycles, a circle assembled in one piece is a cycle");

	//getting base coverage
	setUp.setOption(filterOnBaseCoverage, "--filterOnBaseCoverage", "Filter On Base Coverage");
	setUp.setOption(baseCoverageCutOff, "--baseCoverageCutOff", "Base Coverage Cut Off");
	setUp.setOption(reDetermineReadCounts, "--reDetermineReadCounts", "Map the recruited reads back to the final sequences in every region and add each sequence's mean base coverage as meanBaseCoverage (0 if no read mapped); estimatedPerBaseCoverage keeps the k-mer estimate unless the automatic re-estimate for long repeats or sequences k-mers can't tell apart replaces it");
	setUp.setOption(doNotAutoReDetermineReadCounts, "--doNotAutoReDetermineReadCounts", "By default regions with more than one final sequence re-estimate coverage by mapping reads back when there's a long di- or trinucleotide repeat or when k-mers can't tell the final sequences apart, this turns that off");
	setUp.setOption(writeOutBaseCoveragePerSeq, "--writeOutBaseCoveragePerSeq", "Write Out Base Coverage Per Seq");
	setUp.setOption(keepTemporaryFiles, "--keepTemporaryFiles", "Keep Temporary Files, by default only the final calls are kept");
	masterPars.bamExtractPars_.writeAll_ = keepTemporaryFiles;
	setUp.setOption(keepRawCoverageFile, "--keepRawCoverageFile", "Keep Raw Coverage File");



	setUp.setOption(brInvestPars.mapQualityCutOffForMultiMap_, "--mapQualityCutOffForMultiMapForCovInfo", "map Quality Cut Off For Coverage");
	setUp.setOption(brInvestPars.mapQualityCutOff_, "--mapQualityCutOffForCov", "map Quality Cut Off For Coverage");

	setUp.setOption(lzPars.identity, "--lastzIdentity", "Identity used for lastz when getting reference sequences");
	setUp.setOption(lzPars.coverage, "--lastzCoverage", "Coverage used for lastz when getting reference sequences");
	setUp.setOption(bedFile, "--bed", "Bed file of multiple regions to process", true);
	//setUp.setOption(refDir, "--refDir", "Reference directory created by PathWeaver extractRefSeqsFromGenomes", true);
	setUp.setOption(refDir, "--refDir", "Reference directory created by elucidator extractRefSeqsFromGenomes", false);

	setUp.processDefaultReader( { "--bam" }, true);
	setUp.processDirectoryOutputName(true);
	bool writeOutLogs = false;
	setUp.setOption(writeOutLogs, "--writeOutLogs", "Write Out Logs");
	uint32_t bamReadRetries = 3;
	uint32_t bamReadRetryWait = 5;
	setUp.setOption(bamReadRetries, "--bamReadRetries", "Times to reopen the bam and try a region again after failing to read from the bam");
	setUp.setOption(bamReadRetryWait, "--bamReadRetryWait", "Seconds to wait before the first of the --bamReadRetries, doubles with each retry");

	setUp.finishSetUp(std::cout);
	setUp.startARunLog(setUp.pars_.directoryName_);
	masterPars.pFinderPars_.writeOutAll_ = keepTemporaryFiles;



	spanningReadsPar.numThreads = masterPars.pFinderPars_.numThreads;
	spanningReadsPar.countDuplicates = masterPars.bamExtractPars_.keepMarkedDuplicate_;


	masterPars.pFinderPars_.verbose = setUp.pars_.verbose_;
	//masterPars.pFinderPars_.debug = setUp.pars_.debug_;


	VecStr chroms_in_bam_header;
	{
		BamReader reader;
		reader.Open(setUp.pars_.ioOptions_.firstName_.string());
		auto ref_vec = reader.GetReferenceData();
		for (const auto& ref : ref_vec) {
			chroms_in_bam_header.emplace_back(ref.RefName);
		}
	}


	auto inputRegions = gatherRegions(bedFile.string(), "", setUp.pars_.verbose_);


	//replace any special characters with dashes
	for(auto & region : inputRegions){
		region.uid_ = njh::replaceSpecialCharacters(region.uid_);
	}
	masterPars.region_ = inputRegions.front();
	sortGRegionsByStart(inputRegions);


	std::unique_ptr<MultipleGroupMetaData> meta;
	auto sampName = getPossibleSampleNameFromFnp(
					setUp.pars_.ioOptions_.firstName_);
	if (!masterPars.metaDataFnp.empty()) {

		meta = std::make_unique<MultipleGroupMetaData>(masterPars.metaDataFnp,
				std::set<std::string> { sampName });
	} else {
		meta = std::make_unique<MultipleGroupMetaData>(table { VecStr { "sample",
				"holder" } }, std::set<std::string> { "empty" });
	}

	auto genomeFnp2bit = masterPars.genomeFnp;
	genomeFnp2bit.replace_extension(".2bit");
	masterPars.bamExtractPars_.softClipFilter_.genome2bit_ = genomeFnp2bit;
	masterPars.bamExtractPars_.circularOrigin_.genome2bit_ = genomeFnp2bit;
	masterPars.bamExtractPars_.circularOrigin_.on_ = masterPars.pFinderPars_.trimToCircularGenome;


	njh::LockableJsonLog jLog(njh::files::make_path(setUp.pars_.directoryName_, "extractionLog.json"));

	masterPars.outputDir = setUp.pars_.directoryName_;
//	{
//		bool regionFailed = false;
//		std::stringstream ss;
//		ss << __PRETTY_FUNCTION__ << ", error, couldn't find ref seqs for the following directories: " << "\n";
//		for(const auto & region : inputRegions){
//			auto refSeqs = njh::files::make_path(refDir, region.createUidFromCoordsStrand(), "allRefs.fasta");
//			if(!bfs::exists(refSeqs)){
//				ss << 	region.createUidFromCoordsStrand() << "\n";
//			}
//		}//lol this currently isn't doing anything, maybe change that up?
//		if(regionFailed){
//			throw std::runtime_error{ss.str()};
//		}
//	}
	std::string coverageField = "estimatedPerBaseCoverage";
	if(reDetermineReadCounts){
		coverageField = "meanBaseCoverage";
	}
	//
	bfs::path finalDirectory = njh::files::makeDir(masterPars.outputDir, njh::files::MkdirPar("final"));
	bfs::path partialDirectory = njh::files::makeDir(masterPars.outputDir, njh::files::MkdirPar("partial"));
	masterPars.setFragmentSize(setUp.pars_.ioOptions_.firstName_, sampName, OutOptions(njh::files::make_path(finalDirectory, "fragmentSize.tab.txt")));
	auto allFinalSeqOpts = SeqIOOptions::genFastaOut(njh::files::make_path(finalDirectory, "allFinal.fasta"));
	auto allPartialSeqOpts = SeqIOOptions::genFastaOut(njh::files::make_path(partialDirectory, "allPartial.fasta"));
	SeqOutput allFinalWriter(allFinalSeqOpts);
	SeqOutput allPartialWriter(allPartialSeqOpts);
	allFinalWriter.openOut();
	allPartialWriter.openOut();
	std::mutex allFinalWriterMut;
	std::mutex allPartialWriterMut;
	//get coverage and spanning read info
	brInvestPars.numThreads_ = masterPars.pFinderPars_.numThreads;
	brInvestPars.countDups_ = masterPars.bamExtractPars_.keepMarkedDuplicate_;

	BamRegionInvestigator brInvestor(brInvestPars);
	if(!chromKey.empty()){
		brInvestor.chromRenamingKey_ = BamRegionInvestigator::processChromRenaming(chromKey);
	}
	auto regInfos = brInvestor.getCoverageAndFullSpanningReads(setUp.pars_.ioOptions_.firstName_, inputRegions, spanningReadsPar, genomeFnp2bit);

	brInvestor.writeBasicInfo(regInfos, sampName, OutOptions(njh::files::make_path(finalDirectory, "perBaseCoveragePerRegion.bed")));

	std::unordered_map<std::string,
			std::vector<std::shared_ptr<BamRegionInvestigator::RegionInfo>> >regInfosByUID;
	for (const auto & regInfo : regInfos) {
		regInfosByUID[regInfo->region_.uid_].emplace_back(regInfo);
	}

	auto regionNames = getVectorOfMapKeys(regInfosByUID);
	njh::sort(regionNames);
	njh::concurrent::LockableQueue<std::string> regionsQueue(regionNames);


	concurrent::BamReaderPool bamPool(setUp.pars_.ioOptions_.firstName_, masterPars.pFinderPars_.numThreads);
	bamPool.openBamFile();

	//errors from individual regions, always written to regionErrors.tab.txt (the full extraction log is only written with --writeOutLogs)
	struct RegionError {
		std::string region_;
		std::string type_;
		std::string message_;
	};
	std::vector<RegionError> regionErrors;
	std::mutex regionErrorsMut;
	std::function<void(const std::string &, const std::string &, const std::string &)> addRegionError =
			[&regionErrors,&regionErrorsMut](const std::string & region, const std::string & type, const std::string & message){
		//keep each error to one line of the table
		std::string oneLineMessage = message;
		for(auto & c : oneLineMessage){
			if('\n' == c || '\t' == c || '\r' == c){
				c = ' ';
			}
		}
		std::lock_guard<std::mutex> lock(regionErrorsMut);
		std::cerr << "PathWeaver region " << type << ": " << region << ": " << oneLineMessage << std::endl;
		regionErrors.emplace_back(RegionError{region, type, oneLineMessage});
	};

  std::function<void(const HaploPathFinder::ExtractParams &)> extractPathway;
  extractPathway = [&meta, &regionsQueue, &jLog, &refDir, &addRegionError,
          &finalDirectory, &writeOutBaseCoveragePerSeq, &baseCoverageCutOff,
          &filterOnBaseCoverage, &reDetermineReadCounts, &doNotAutoReDetermineReadCounts,
          &setUp, &coverageField,
          &ignoreFailedTrim, &reEstimateCoverageWithAllContigs, &genomeFnp2bit,
          &writeOutLogs, &expandEndRegions, &expandRegionBy,
          &regInfosByUID, &noTrim, &subNumThreads,
          &bamPool, &bamReadRetries, &bamReadRetryWait,
          &allFinalWriter, &allPartialWriter, &allFinalWriterMut, &allPartialWriterMut,
          &keepTemporaryFiles, &brInvestor, chroms_in_bam_header](const HaploPathFinder::ExtractParams &inputPars) {
    std::string regionName;
    BamExtractor bExtractor(setUp.pars_.verbose_);
    bExtractor.debug_ = setUp.pars_.debug_;
    const bfs::path bamFnp = setUp.pars_.ioOptions_.firstName_;
    TwoBit::TwoBitFile tReader(genomeFnp2bit);
    auto bamReader = bamPool.popReader();
    //after one failed read every later read of the open bam fails too, so it has to be reopened before it's used again
    bool bamNeedsReopen = false;
    auto extractReads = [&](const OutOptions & outOpts, const std::vector<GenomicRegion> & regions,
                            const BamExtractor::extractReadsWtihCrossRegionMappingPars & extractPars) {
      for (uint32_t attempt = 0;; ++attempt) {
        try {
          if (bamNeedsReopen) {
            dropCachedFile(bamFnp);
            if (!bamReader->Open(bamFnp.string()) || !bamReader->LocateIndex()) {
              throw BamReadError{"couldn't reopen " + bamFnp.string() + ": " + bamReader->GetErrorString()};
            }
            bamNeedsReopen = false;
          }
          auto attemptOutOpts = outOpts;
          if (attempt > 0) {
            //the failed attempt left incomplete files under its own name
            attemptOutOpts.outFilename_ = outOpts.outFilename_.string() + "_retry" + estd::to_string(attempt);
          }
          return bExtractor.extractReadsWtihCrossRegionMapping(*bamReader, attemptOutOpts, regions, extractPars);
        } catch (const BamReadError & e) {
          bamNeedsReopen = true;
          if (attempt >= bamReadRetries) {
            throw;
          }
          const std::chrono::seconds wait(static_cast<uint64_t>(bamReadRetryWait) << std::min<uint32_t>(attempt, 10));
          std::cerr << njh::pasteAsStr("PathWeaver region bamReadRetry: ", regionName, ": retry ", attempt + 1, " of ", bamReadRetries,
                                       " in ", wait.count(), "s: ", e.what(), "\n") << std::flush;
          std::this_thread::sleep_for(wait);
        }
      }
    };
    while (regionsQueue.getVal(regionName)) {
      HaploPathFinder::ExtractParams parsForRegion = inputPars;
      parsForRegion.pFinderPars_.numThreads = subNumThreads;
      //region.setUidWtihCoords();
      auto regionDir = njh::files::makeDir(parsForRegion.outputDir,
                                           njh::files::MkdirPar(regionName));
//					auto refAlignsDir = njh::files::makeDir(regionDir,
//							njh::files::MkdirPar("refAlignments"));
      uint64_t maxLen = 350;
      const auto &regInfo = regInfosByUID.at(regionName);
      if (!noTrim) {
        parsForRegion.pFinderPars_.inputSeqs.clear();
        for (const auto &reg: regInfo) {
          auto refSeqsFnp = njh::files::make_path(refDir, reg->region_.createUidFromCoordsStrand(), "allRefs.fasta");

          if (bfs::exists(refSeqsFnp)) {
            auto refSeqsOpts = SeqIOOptions::genFastaIn(refSeqsFnp);
            if (!parsForRegion.pFinderPars_.rawInputSeqs) {
              refSeqsOpts.lowerCaseBases_ = "upper";
            }
            addOtherVec(parsForRegion.pFinderPars_.inputSeqs, SeqInput::getSeqVec<seqInfo>(refSeqsOpts, maxLen));
            parsForRegion.pFinderPars_.trimToInputSeqs = true;
          } else {
            parsForRegion.pFinderPars_.inputSeqs.emplace_back(reg->region_.extractSeq(tReader));
            if (!parsForRegion.pFinderPars_.rawInputSeqs) {
              readVec::handelLowerCaseBases(parsForRegion.pFinderPars_.inputSeqs, "upper");
            }
            parsForRegion.pFinderPars_.trimToInputSeqs = true;
          }
        }
        if (keepTemporaryFiles) {
          //write out the allRefsFile
          SeqOutput::write(parsForRegion.pFinderPars_.inputSeqs,
                           SeqIOOptions::genFastaOut(
                                   njh::files::make_path(regionDir, "allRefs.fasta")));
        }
        readVec::getMaxLength(parsForRegion.pFinderPars_.inputSeqs, maxLen);
        parsForRegion.pFinderPars_.adjustIfLongRepeatsInInputSeqs();
      } else {
        parsForRegion.pFinderPars_.trimToInputSeqs = false;
      }

      Json::Value logValue;
      std::string sampName = getPossibleSampleNameFromFnp(bamFnp);
      auto extractionDir = njh::files::makeDir(regionDir, njh::files::MkdirPar(sampName + "_extraction"));
      try {
        auto extractedOpts = setUp.pars_.ioOptions_;
        extractedOpts.out_.outFilename_ = njh::files::make_path(extractionDir, "extracted");

        std::vector<GenomicRegion> regionsUsed;
        for (const auto &reg: regInfo) {
          regionsUsed.emplace_back(reg->region_);
        	for(const auto & key : brInvestor.chromRenamingKey_) {
        		if(std::string::npos != regionsUsed.back().chrom_.find(key.first)) {
        			auto new_chrom_name = njh::replaceString(regionsUsed.back().chrom_, key.first, key.second);
        			if (njh::in(new_chrom_name, chroms_in_bam_header)) {
        				regionsUsed.back().chrom_ = new_chrom_name;
        			}
        		}
        	}
        }
        for (auto &regionUsed: regionsUsed) {
          if (expandEndRegions) {
            regionUsed.start_ = regionUsed.start_ > expandRegionBy ? regionUsed.start_ - expandRegionBy : 0;
            regionUsed.end_ += expandRegionBy;
          }
        }

        uint64_t bases  = 0;
        uint32_t lenSum = 0;
        for(const auto & reg : regInfo){
          bases += reg->coverage_;
          lenSum += reg->region_.getLen();
        }
        auto perBaseCoverage = bases/static_cast<double>(lenSum);
        if(perBaseCoverage > parsForRegion.maxPerBaseCoverage){
          parsForRegion.bamExtractPars_.percentSubSample_ = parsForRegion.maxPerBaseCoverage/perBaseCoverage;
          perBaseCoverage = parsForRegion.maxPerBaseCoverage;
        }

        auto regionExtracted = extractReads(extractedOpts.out_, regionsUsed, parsForRegion.bamExtractPars_);
        //record strand-bias k-mer correction activity for the basic info table (counts are per extraction, shared by the regions extracted together)
        for(auto & reg : regInfo){
          reg->strandBiasKmerCorrectionPasses_ = regionExtracted.strandBiasKmerCorrectionPasses_;
          reg->strandBiasKmerCorrectedReads_ = regionExtracted.strandBiasKmerCorrectedReads_;
          reg->strandBiasKmerCorrectedBases_ = regionExtracted.strandBiasKmerCorrectedBases_;
        }

        if (keepTemporaryFiles) {
          OutOptions extractedReadsStatsFileOpts(njh::files::make_path(extractionDir, "extractedReadsStats.tab.txt"));
          OutputStream extractedReadsStatsFileOut(extractedReadsStatsFileOpts);
          regionExtracted.log(extractedReadsStatsFileOut, setUp.pars_.ioOptions_.firstName_);
        }


        if (parsForRegion.pFinderPars_.autoDetermineKCuts) {
//							uint64_t bases  = 0;
//							uint32_t lenSum = 0;
//							for(const auto & reg : regInfo){
//								bases += reg->coverage_;
//								lenSum += reg->region_.getLen();
//							}
//							auto perBaseCoverage = bases/static_cast<double>(lenSum);
          if (perBaseCoverage > 100 || parsForRegion.pFinderPars_.forceDetermineKCuts) {
            parsForRegion.pFinderPars_.kmerKOcurrenceCutOffs.clear();
            for (const auto &perc: parsForRegion.pFinderPars_.autoDetermineKCutsPercentages) {
              parsForRegion.pFinderPars_.kmerKOcurrenceCutOffs.emplace_back(round(perBaseCoverage * perc));
            }
          }
        }

        auto PWRes = PathFinderFromSeqsDev(regionExtracted, regionDir, sampName, parsForRegion.pFinderPars_, meta);
        logValue = PWRes.log_;
        for(const auto & cleanUpError : PWRes.cleanUpErrors_){
          addRegionError(regionName, "cleanUpFailed", cleanUpError);
        }
        auto outputOpts = SeqIOOptions::genFastaIn(
                njh::files::make_path(regionDir, sampName, "output_aboveCutOff.fasta"), true);

        if (outputOpts.inExists()) {
          if (logValue.isMember("bestTotalInputReads")) {
            //this is gonna get complicated
            for (auto &reg: regInfo) {
              reg->totalFinalReads_ = logValue["bestTotalInputReads"].asUInt();;
            }
          }
          SeqInput reader(outputOpts);
          if (!reader.isFirstEmpty()) {
            std::vector<std::shared_ptr<seqInfo>> outputSeqs = reader.readAllReadsPtrs<seqInfo>();
            double medianAvgRedLen = logValue["readLengthMedian"].asDouble();
            //std::cout << "outputSeqs.size() : " << outputSeqs.size() << std::endl;
            //get trim status
            bool failFilters = outputSeqs.empty();
            std::vector<uint32_t> removeSeqPositions;
            if (noTrim) {
              failFilters = true;
            } else {
              for (const auto seqPos: iter::range(outputSeqs.size())) {
                const auto &seq = outputSeqs[seqPos];
                MetaDataInName seqMeta(seq->name_);
                //std::cout << seq->name_ << " " << njh::colorBool(seqMeta.getMeta<bool>("trimStatus"))<< std::endl;
                if (!seqMeta.getMeta<bool>("trimStatus")) {
                  if (ignoreFailedTrim) {
                    removeSeqPositions.push_back(seqPos);
                  } else {
                    failFilters = true;
                    break;
                  }
                }
              }
            }

            //when re-estimating coverage with all contigs (the default), every contig goes through the final processing (coverage
            //re-estimate included); afterwards the non-spanning ones are written to partial/, and with no spanning
            //contig, or without --ignoreFailedTrim when any contig doesn't span, all of them are
            bool routeAllToPartial = false;
            bool anySpanning = false;
            //with --ignoreFailedTrim and --doNotReEstimateCoverageWithAllContigs the non-spanning contigs skip the final processing and go to partial/ as they are
            std::vector<seqInfo> nonSpanningSeqs;
            if (reEstimateCoverageWithAllContigs && !noTrim) {
              uint32_t spanning = 0;
              for (const auto &seq: outputSeqs) {
                if (MetaDataInName(seq->name_).getMeta<bool>("trimStatus")) {
                  ++spanning;
                }
              }
              anySpanning = spanning > 0;
              routeAllToPartial = 0 == spanning || (spanning < outputSeqs.size() && !ignoreFailedTrim);
              failFilters = outputSeqs.empty();
            } else if (ignoreFailedTrim) {
              for (const auto pos: removeSeqPositions) {
                nonSpanningSeqs.emplace_back(*outputSeqs[pos]);
              }
              for (const auto pos: iter::reversed(removeSeqPositions)) {
                outputSeqs.erase(outputSeqs.begin() + pos);
              }
              failFilters = outputSeqs.empty();
            }

            VecStr uidCoords;
            for (const auto &reg: regInfo) {
              uidCoords.emplace_back(reg->region_.createUidFromCoordsStrand());
            }
            //add region meta info
            for (auto &seq: outputSeqs) {
              MetaDataInName seqMeta(seq->name_);

              seqMeta.addMeta("regionUID", regionName);
              seqMeta.addMeta("regionCoords", njh::conToStr(uidCoords, ","));
              seqMeta.resetMetaInName(seq->name_);
            }
            for (auto &seq: nonSpanningSeqs) {
              MetaDataInName seqMeta(seq.name_);
              seqMeta.addMeta("regionUID", regionName);
              seqMeta.addMeta("regionCoords", njh::conToStr(uidCoords, ","));
              seqMeta.resetMetaInName(seq.name_);
            }

            if (!failFilters) {

              auto finalSeqsOnClusters = cluster::convertVectorToClusterVector<cluster>(outputSeqs);
//									auto finalKeptSeqOpts = SeqIOOptions::genFastaOut(njh::files::make_path(regionDir, sampName, "finalKeptTrimedSeqs.fasta"));
//									SeqOutput::write(finalSeqsOnClusters, finalKeptSeqOpts);
              auto finalInfoRegionDir = njh::files::make_path(finalDirectory, regionName);
              //k-mers shared between final sequences, like those within long repeats, throw off the k-mer based coverage estimate
              bool replaceKmerCoverage = false;
              if (!doNotAutoReDetermineReadCounts && finalSeqsOnClusters.size() > 1) {
                const auto &finderPars = parsForRegion.pFinderPars_;
                auto finalSeqStrs = readVec::getSeqs(finalSeqsOnClusters);
                replaceKmerCoverage =
                        std::any_of(finalSeqStrs.begin(), finalSeqStrs.end(), [&finderPars](const std::string &seq) { return finderPars.hasLongRepeat(seq); }) ||
                        std::any_of(finderPars.inputSeqs.begin(), finderPars.inputSeqs.end(), [&finderPars](const seqInfo &seq) { return finderPars.hasLongRepeat(seq.seq_); }) ||
                        !CoverageEstimator::kmersCanTellApart(finalSeqStrs, finderPars.estimatorKlen);
              }
              const auto finalSeqsBeforeReMapping = finalSeqsOnClusters;
              if (reDetermineReadCounts || replaceKmerCoverage) {
                njh::files::makeDir(njh::files::MkdirPar{finalInfoRegionDir});
                auto r1Fnp = njh::files::make_path(regionDir, sampName, "filteredExtractedPairs_R1.fastq");
                auto r2Fnp = njh::files::make_path(regionDir, sampName, "filteredExtractedPairs_R2.fastq");
                auto singlesFnp = njh::files::make_path(regionDir, sampName, "filteredSingles.fastq");
                uint64_t maxReadLen = 0;
                auto getMaxLenFromFile = [&maxReadLen](const bfs::path &seqFnp) {
                  if (bfs::exists(seqFnp)) {
                    SeqInput reader(SeqIOOptions::genFastqIn(seqFnp));
                    reader.openIn();
                    seqInfo seq;
                    while (reader.readNextRead(seq)) {
                      readVec::getMaxLength(seq, maxReadLen);
                    }
                  }
                };
                getMaxLenFromFile(r1Fnp);
                getMaxLenFromFile(r2Fnp);
                getMaxLenFromFile(singlesFnp);
                comparison allowableErrors;
                allowableErrors.oneBaseIndel_ = 0.2;
                allowableErrors.twoBaseIndel_ = 0.2;
                allowableErrors.largeBaseIndel_ = 0.2;


                std::vector<refVariants> refVariationInfo;
                for (const auto refPos: iter::range(finalSeqsOnClusters.size())) {
                  refVariationInfo.emplace_back(finalSeqsOnClusters[refPos].seqBase_);
                }
                {
                  //contigs longer than this are compared without a full alignment, its table would take over 400 MB
                  constexpr uint32_t longContigLen = 5000;
                  aligner contigAligner(maxReadLen, gapScoringParameters(5, 1, 5, 1, 5, 1), substituteMatrix(2, -2), true);
                  contigAligner.weighHomopolymers_ = true;
                  for (const auto refPos: iter::range(finalSeqsOnClusters.size())) {
                    for (const auto refSubPos: iter::range(finalSeqsOnClusters.size())) {
                      if (refPos == refSubPos) {
                        continue;
                      }
                      const auto &otherSeq = finalSeqsOnClusters[refSubPos].seqBase_;
                      if (std::max(len(refVariationInfo[refPos].seqBase_), len(otherSeq)) > longContigLen) {
                        LongContigVariants::addMismatches(refVariationInfo[refPos], otherSeq, contigAligner, LongContigVariants::Pars{});
                      } else {
                        refVariationInfo[refPos].addVariant(otherSeq, contigAligner, false);
                      }
                    }
                  }
                }
                //only ever holds a read and the stretches of the contigs it's compared to. The table's edges are reset for
                //every alignment, so one sized to the contigs would make every read pay for their length
                aligner alignerObj(maxReadLen * 3, gapScoringParameters(5, 1, 0, 0, 0, 0), substituteMatrix(2, -2), false);
                alignerObj.weighHomopolymers_ = true;
                allowableErrors.lqMismatches_ = 2;
                allowableErrors.hqMismatches_ = 1;
                allowableErrors.distances_.query_.coverage_ = parsForRegion.bamExtractPars_.percInRegion_;
                uint64_t minLen = std::numeric_limits<uint64_t>::max();
                readVec::getMinLength(finalSeqsOnClusters, minLen);
                if (minLen < medianAvgRedLen) {
                  allowableErrors.distances_.query_.coverage_ = parsForRegion.bamExtractPars_.percInRegion_ * minLen / medianAvgRedLen;
                }


                std::vector<kmerInfo> refInfos;
                double matchingKmerCutOff = 0.50;
                //9-mers: in AT-rich sequence a contig of a few hundred bases already holds most 5-mers, so shorter k-mers let nearly every read through
                uint32_t matchingKmerLen = 9;


                for (const auto &clus: finalSeqsOnClusters) {
                  refInfos.emplace_back(clus.seqBase_.seq_, matchingKmerLen, false);
                }

                uint32_t unmappable = 0;
                uint32_t indeterminate = 0;
                uint32_t multiMapping = 0;
                std::unordered_map<std::string, std::set<std::string>> uniqueSeqs;
                std::unordered_map<std::string, std::vector<seqInfo>> multiMappingSeqs;
                std::set<std::string> allReadInSamples;
                std::unordered_map<std::string, std::map<uint32_t, std::unordered_map<std::string, double>>> baseCoverrage;

                //the stretches of a contig a read is aligned to: the diagonals (contig pos - read pos) its k-mers hit at least
                //a fifth as often as the most hit diagonal, plus a read length either side, as [start, end). Diagonals too far
                //apart for their stretches to touch, like the copies of a long repeat, are separate stretches. Empty when no
                //diagonal has enough hits for the read to pass the error cut offs below: in a long AT-rich contig any read
                //shares k-mers by chance, spread over the whole contig
                constexpr double minDiagonalHitsFrac = 0.15;
                auto getAlignWindows = [&refInfos](const kmerInfo &readInfo, const uint64_t refPos, const uint32_t readLen,
                                                   const uint32_t refLen) {
                  std::vector<std::pair<uint32_t, uint32_t>> windows;
                  std::unordered_map<int64_t, uint32_t> diagonalHits;
                  for (const auto &readKmer: readInfo.kmers_) {
                    auto refKmer = refInfos[refPos].kmers_.find(readKmer.first);
                    if (refKmer == refInfos[refPos].kmers_.end()) {
                      continue;
                    }
                    for (const auto readKPos: readKmer.second.positions_) {
                      for (const auto refKPos: refKmer->second.positions_) {
                        ++diagonalHits[static_cast<int64_t>(refKPos) - static_cast<int64_t>(readKPos)];
                      }
                    }
                  }
                  uint32_t mostHits = 0;
                  for (const auto &diag: diagonalHits) {
                    mostHits = std::max(mostHits, diag.second);
                  }
                  if (mostHits < 2 || mostHits < minDiagonalHitsFrac * std::min(readLen, refLen)) {
                    return windows;
                  }
                  const uint32_t minHits = std::max<uint32_t>(2, mostHits / 5);
                  std::vector<int64_t> diagonals;
                  for (const auto &diag: diagonalHits) {
                    if (diag.second >= minHits) {
                      diagonals.emplace_back(diag.first);
                    }
                  }
                  njh::sort(diagonals);
                  for (const auto diag: diagonals) {
                    const auto start = static_cast<uint32_t>(std::max<int64_t>(0, diag - readLen));
                    const auto end = static_cast<uint32_t>(std::min<int64_t>(refLen, diag + 2 * static_cast<int64_t>(readLen)));
                    if (!windows.empty() && start <= windows.back().second) {
                      windows.back().second = std::max(windows.back().second, end);
                    } else {
                      windows.emplace_back(start, end);
                    }
                  }
                  return windows;
                };
                //aligns a read to the stretch of a contig given by getAlignWindows it fits best (profiling the alignment if
                //asked); returns where that stretch starts in the contig, to add to the contig positions of the alignment, or
                //-1 when there's nowhere in the contig to align it to
                auto alignReadToContig = [&getAlignWindows, &finalSeqsOnClusters, &alignerObj](const uint64_t refPos, const seqInfo &read,
                                                                                                const kmerInfo &readInfo, const bool profile) -> int64_t {
                  const auto &ref = finalSeqsOnClusters[refPos].seqBase_;
                  const auto windows = getAlignWindows(readInfo, refPos, len(read), len(ref));
                  if (windows.empty()) {
                    return -1;
                  }
                  auto subRef = [&ref](const std::pair<uint32_t, uint32_t> &window) {
                    return ref.getSubRead(window.first, window.second - window.first);
                  };
                  size_t best = 0;
                  if (windows.size() > 1) {
                    double bestScore = std::numeric_limits<double>::lowest();
                    for (const auto pos: iter::range(windows.size())) {
                      alignerObj.alignCacheGlobal(subRef(windows[pos]), read);
                      if (alignerObj.parts_.score_ > bestScore) {
                        bestScore = alignerObj.parts_.score_;
                        best = pos;
                      }
                    }
                  }
                  const auto refWindow = subRef(windows[best]);
                  alignerObj.alignCacheGlobal(refWindow, read);
                  if (profile) {
                    alignerObj.profilePrimerAlignment(refWindow, read);
                  }
                  return windows[best].first;
                };

                //a read has to align over percInRegion of the shorter of itself and the contig it maps to
                const double requiredQueryCovFrac = parsForRegion.bamExtractPars_.percInRegion_;
                auto increaseMapCounts = [&requiredQueryCovFrac, &unmappable, &indeterminate, &uniqueSeqs, &multiMappingSeqs, &refInfos, &finalSeqsOnClusters, &alignerObj,
                        &allowableErrors, &refVariationInfo, &matchingKmerLen, &allReadInSamples, &multiMapping,
                        &baseCoverrage, &alignReadToContig](const seqInfo &reMapSeq, const double matchingKmerCutOff) {
                  allReadInSamples.emplace(reMapSeq.name_);
                  //best score to be used to get all the references that map within a certain distance to this latter
                  double bestScore = 0;
                  kmerInfo reMappingSeqInfo(reMapSeq.seq_, matchingKmerLen, false);
                  std::vector<uint64_t> bestRefs;
                  uint32_t subSize = len(reMapSeq) * allowableErrors.distances_.query_.coverage_;
                  for (const auto refPos: iter::range(finalSeqsOnClusters.size())) {
                    //											if(reMappingSeqInfo.compareSubKmersToFull(refInfos[refPos],
                    //															0,
                    //															subSize).second < matchingKmerCutOff &&
                    //
                    //													reMappingSeqInfo.compareSubKmersToFull(refInfos[refPos],
                    //															len(reMapSeq) - subSize,
                    //															subSize).second < matchingKmerCutOff) {
                    //
                    //												continue;
                    //											}
                    if (reMappingSeqInfo.compareKmers(refInfos[refPos]).second < matchingKmerCutOff &&
                        reMappingSeqInfo.compareSubKmersToFull(refInfos[refPos], 0, subSize).second <
                        matchingKmerCutOff &&
                        reMappingSeqInfo.compareSubKmersToFull(refInfos[refPos], len(reMapSeq) - subSize,
                                                               subSize).second < matchingKmerCutOff) {
                      continue;
                    }
                    //std::cout << __PRETTY_FUNCTION__ << " " << __LINE__ << std::endl;
                    const auto &ref = finalSeqsOnClusters[refPos];
                    if (alignReadToContig(refPos, reMapSeq, reMappingSeqInfo, true) < 0) {
                      continue;
                    }
                    const double requiredQueryCoverage = requiredQueryCovFrac * std::min<double>(len(reMapSeq), len(ref.seqBase_)) / len(reMapSeq);
                    if (alignerObj.comp_.distances_.query_.coverage_ >= requiredQueryCoverage &&
                        allowableErrors.passErrorProfile(alignerObj.comp_)) {
                      //if the current score is a certain amount within the best score and doesn't have large gaps then put it
                      //into the vector for possible match
                      if (alignerObj.parts_.score_ > bestScore) {
                        bestScore = alignerObj.parts_.score_;
                        bestRefs.clear();
                        bestRefs.emplace_back(refPos);
                      } else if (alignerObj.parts_.score_ == bestScore) {
                        bestRefs.emplace_back(refPos);
                      }
                    }
                  }

                  if (bestRefs.size() == 1) {
                    //if only matching one, then place with that one
                    uniqueSeqs[finalSeqsOnClusters[bestRefs.front()].seqBase_.name_].emplace(reMapSeq.name_);
                    const uint32_t refOffset = alignReadToContig(bestRefs.front(), reMapSeq, reMappingSeqInfo, false);
                    for (const auto seqAlignPos: iter::range(alignerObj.alignObjectA_.seqBase_.seq_.size())) {
                      if (alignerObj.alignObjectA_.seqBase_.seq_[seqAlignPos] != '-' &&
                          alignerObj.alignObjectB_.seqBase_.seq_[seqAlignPos] != '-') {
                        baseCoverrage[finalSeqsOnClusters[bestRefs.front()].seqBase_.name_][refOffset + alignerObj.getSeqPosForAlnAPos(
                                seqAlignPos)][reMapSeq.name_] = 1;
                      }
                    }
                  } else if (bestRefs.size() == 0) {
                    //if no mappable candidates found, put into un-mappable
                    ++unmappable;
                  } else {
                    VecStr matchingRefNames;
                    for (const auto &refPos: bestRefs) {
                      matchingRefNames.emplace_back(finalSeqsOnClusters[refPos].seqBase_.name_);
                    }
                    std::vector<uint64_t> matchingRefs;
                    for (const auto &refPos: bestRefs) {
                      //get the current snp info for the current ref to the other matching refs
                      auto seqSnpPosBases = refVariationInfo[refPos].getVariantSnpLociMap(matchingRefNames, 0);
                      const uint32_t refOffset = alignReadToContig(refPos, reMapSeq, reMappingSeqInfo, true);
                      //determine the snps for this current read to this ref
                      std::unordered_map<uint32_t, char> currentSnps;
                      for (const auto &m: alignerObj.comp_.distances_.mismatches_) {
                        currentSnps[refOffset + m.second.refBasePos] = m.second.seqBase;
                      }
                      //												printOutMapContents(currentSnps, "\t", std::cout);
                      //												std::cout << std::endl;
                      //												for(const auto & seqSnps : seqSnpPosBases){
                      //													std::cout << seqSnps.first << std::endl;
                      //													std::cout << "\t" << njh::conToStr(seqSnps.second) << std::endl;
                      //												}
                      bool pass = true;
                      uint32_t queryStart = refOffset + alignerObj.getSeqPosForAlnAPos(
                              alignerObj.alignObjectB_.seqBase_.seq_.find_first_not_of("-"));
                      uint32_t queryStop = refOffset + alignerObj.getSeqPosForAlnAPos(
                              alignerObj.alignObjectB_.seqBase_.seq_.find_last_not_of("-"));
                      //												std::cout << "queryStart: " << queryStart << std::endl;
                      //												std::cout << "queryStop:  "  << queryStop << std::endl;
                      //iterate over segregating snps locations
                      for (const auto &loc: seqSnpPosBases) {
                        if (loc.first < queryStart || loc.first > queryStop) {
                          continue;
                        }
                        //determine if current read has a snp at location
                        auto search = currentSnps.find(loc.first);
                        if (search != currentSnps.end()) {
                          //if it does have a snp here, check to see if it is a known variant, if it is the read doesn't pass
                          if (njh::in(search->second, loc.second)) {
                            pass = false;
                            break;
                          }
                        }
                      }
                      if (pass) {
                        auto seqSnpPos = refVariationInfo[refPos].getVariantSnpLoci(matchingRefNames, 0);
                        //													std::cout << "snp loci" << std::endl;
                        //													std::cout << "\t" << njh::conToStr(seqSnpPos) << std::endl;

                        for (const auto &loc: seqSnpPos) {
                          if (loc < queryStart || loc > queryStop) {
                            continue;
                          }
                          //determine if current read has a snp at location
                          if (currentSnps.find(loc) == currentSnps.end()) {
                            //if there is a gap here, don't believe it either
                            if (alignerObj.alignObjectB_.seqBase_.seq_[alignerObj.getAlignPosForSeqAPos(loc - refOffset)] == '-') {
                              pass = false;
                              break;
                            }
                          }
                        }
                      }
                      //												std::cout << njh::colorBool(pass) << std::endl;
                      //												if(!pass){
                      //													std::stringstream ss;
                      //													std::cerr << __PRETTY_FUNCTION__ << "  " << __LINE__ << " error, no pass: name: " << reMapSeq.name_ <<  " in "  << region.uid_  << std::endl;
                      //													//throw std::runtime_error{ss.str()};
                      //													exit(1);
                      //												}
                      //if all the segregating check out, put this ref in the matchingRefs
                      if (pass) {
                        matchingRefs.emplace_back(refPos);
                      }
                    }
                    if (matchingRefs.size() == 1) {
                      //if only one matching ref, add to it
                      uniqueSeqs[finalSeqsOnClusters[matchingRefs.front()].seqBase_.name_].emplace(reMapSeq.name_);
                      const uint32_t refOffset = alignReadToContig(matchingRefs.front(), reMapSeq, reMappingSeqInfo, false);
                      for (const auto seqAlignPos: iter::range(alignerObj.alignObjectA_.seqBase_.seq_.size())) {
                        if (alignerObj.alignObjectA_.seqBase_.seq_[seqAlignPos] != '-' &&
                            alignerObj.alignObjectB_.seqBase_.seq_[seqAlignPos] != '-') {
                          baseCoverrage[finalSeqsOnClusters[matchingRefs.front()].seqBase_.name_][refOffset + alignerObj.getSeqPosForAlnAPos(
                                  seqAlignPos)][reMapSeq.name_] = 1;
                        }
                      }
                    } else if (matchingRefs.size() == 0) {
                      //if none of the ref work out, put it in indeterminate
                      ++indeterminate;
                    } else {
                      //if there is more than one matching ref, put it in ties
                      njh::sort(matchingRefs);
                      std::string refMixName = njh::conToStr(matchingRefs, "_");
                      multiMappingSeqs[refMixName].emplace_back(reMapSeq);
                      ++multiMapping;
                    }
                  }

                };

                auto checkFileIncreaseCount = [&increaseMapCounts, &matchingKmerCutOff](const bfs::path &seqFnp) {
                  if (bfs::exists(seqFnp)) {
                    seqInfo reMappingSeq;
                    SeqInput remapReader(SeqIOOptions::genFastqIn(seqFnp));
                    remapReader.openIn();
                    while (remapReader.readNextRead(reMappingSeq)) {
                      increaseMapCounts(reMappingSeq, matchingKmerCutOff);
                    }
                  }
                };
                //std::cout << __PRETTY_FUNCTION__ << " " << __LINE__ << std::endl;
                checkFileIncreaseCount(r1Fnp);
                checkFileIncreaseCount(r2Fnp);
                checkFileIncreaseCount(singlesFnp);
                //std::cout << __PRETTY_FUNCTION__ << " " << __LINE__ << std::endl;
                std::unordered_map<std::string, double> uniqueMapFrac;
                std::unordered_map<std::string, double> finalTotals;
                double totalUniques = 0;
                for (const auto &uni: uniqueSeqs) {
                  totalUniques += uni.second.size();
                  finalTotals[uni.first] = uni.second.size();
                }
                for (const auto &clus: finalSeqsOnClusters) {
                  if (njh::in(clus.seqBase_.name_, uniqueSeqs)) {
                    uniqueMapFrac[clus.seqBase_.name_] = uniqueSeqs[clus.seqBase_.name_].size() / totalUniques;
                  } else {
                    /**@todo might want to use a different amount or just get rid of the read, worried about low coverage*/
                    uniqueMapFrac[clus.seqBase_.name_] = totalUniques > 0 ? 1 / totalUniques : 1;
                  }
                }
                //filter in case mate was already found
                std::unordered_map<std::string, std::vector<seqInfo>> filteredMultiMappingSeqs;
                for (const auto &multi: multiMappingSeqs) {
                  for (const auto &seqName: multi.second) {
                    bool found = false;
                    for (const auto &uni: uniqueSeqs) {
                      if (njh::in(seqName.name_, uni.second)) {
                        found = true;
                        break;
                      }
                    }
                    if (!found) {
                      filteredMultiMappingSeqs[multi.first].emplace_back(seqName);
                    }
                  }
                }
                for (const auto &multi: filteredMultiMappingSeqs) {
                  auto refPoss = vecStrToVecNum<uint32_t>(tokenizeString(multi.first, "_"));
                  double totalFrac = 0;
                  for (const auto &pos: refPoss) {
                    totalFrac += uniqueMapFrac[finalSeqsOnClusters[pos].seqBase_.name_];
                  }
                  auto names = readVec::getNames(multi.second);
                  std::set<std::string> namesSet(names.begin(), names.end());

                  for (const auto &pos: refPoss) {
                    //											std::cout << "pos: " << pos << std::endl;
                    //											std::cout << "multi.second.size(): " << multi.second.size() << std::endl;
                    //											std::cout << "multi.second.size() * (uniqueMapFrac[finalSeqsOnClusters[pos].seqBase_.name_]/totalFrac): " <<  multi.second.size() * (uniqueMapFrac[finalSeqsOnClusters[pos].seqBase_.name_]/totalFrac) << std::endl;
                    finalTotals[finalSeqsOnClusters[pos].seqBase_.name_] +=
                            namesSet.size() * (uniqueMapFrac[finalSeqsOnClusters[pos].seqBase_.name_] / totalFrac);
                    for (const auto &reMapSeq: multi.second) {
                      const kmerInfo reMappingSeqInfo(reMapSeq.seq_, matchingKmerLen, false);
                      const uint32_t refOffset = alignReadToContig(pos, reMapSeq, reMappingSeqInfo, false);
                      for (const auto seqAlignPos: iter::range(alignerObj.alignObjectA_.seqBase_.seq_.size())) {
                        if (alignerObj.alignObjectA_.seqBase_.seq_[seqAlignPos] != '-' &&
                            alignerObj.alignObjectB_.seqBase_.seq_[seqAlignPos] != '-') {
                          baseCoverrage[finalSeqsOnClusters[pos].seqBase_.name_][refOffset + alignerObj.getSeqPosForAlnAPos(
                                  seqAlignPos)].emplace(reMapSeq.name_,
                                                        uniqueMapFrac[finalSeqsOnClusters[pos].seqBase_.name_] /
                                                        totalFrac);
                        }
                      }
                    }
                  }
                }

                for (auto &clus: finalSeqsOnClusters) {
                  clus.seqBase_.cnt_ = std::round(finalTotals[clus.seqBase_.name_]);
                }

                readVec::allSetFractionByTotalCount(finalSeqsOnClusters);
                /**@todo consider putting a fraction cut off to include final
                 *
                 */
                readVecSorter::sort(finalSeqsOnClusters);


                std::unordered_map<std::string, uint32_t> nameKey;
                uint32_t namePos = 0;
                for (const auto &clus: finalSeqsOnClusters) {
                  nameKey[clus.seqBase_.name_] = namePos;
                  ++namePos;
                }
                //for each contig with any mapped read, the coverage at every position of the contig, 0 where no read aligned
                std::unordered_map<uint32_t, std::vector<double>> baseCoveragesFinal;
                for (const auto &b: baseCoverrage) {
                  auto &perPos = baseCoveragesFinal[nameKey[b.first]];
                  perPos.assign(len(finalSeqsOnClusters[nameKey[b.first]].seqBase_), 0);
                  for (const auto &pos: b.second) {
                    double baseTotal = 0;
                    for (const auto &readWeight: pos.second) {
                      baseTotal += readWeight.second;
                    }
                    if (pos.first < perPos.size()) {
                      perPos[pos.first] = baseTotal;
                    }
                  }
                }


                for (const auto &bCov: baseCoveragesFinal) {
                  double meanCoverage = 0;
                  //mean over the contig without its first and last 25 bases when it is longer than 60 bases
                  if (bCov.second.size() > 60) {
                    meanCoverage = vectorMean(getSubVector(bCov.second, 25, bCov.second.size() - 50));
                  } else {
                    meanCoverage = vectorMean(bCov.second);
                  }
                  //										if(std::string::npos != finalSeqsOnClusters[bCov.first].seqBase_.name_.find(region.uid_)){
                  //											uint32_t pos = 0;
                  //											for(const auto & b : bCov.second){
                  //												std::cout  << pos << "\t"<< b << std::endl;
                  //												++pos;
                  //											}
                  //											std::cout << std::endl;
                  //											std::cout << vectorMean(getSubVector(bCov.second, 25, finalSeqsOnClusters[bCov.first].seqBase_.seq_.size() - 50)) << std::endl;
                  //											std::cout << vectorMean(bCov.second) << std::endl;
                  //											uint32_t below = 0;
                  //											for(auto pos : iter::range<uint32_t>(25, finalSeqsOnClusters[bCov.first].seqBase_.seq_.size() - 50)){
                  //												if(bCov.second[pos] < baseCoverageCutOff){
                  //													++below;
                  //												}
                  //											}
                  //											std::cout << getPercentageString(below, finalSeqsOnClusters[bCov.first].seqBase_.seq_.size() - 50 - 25) << std::endl;
                  //											std::cout << std::endl;
                  //										}
                  MetaDataInName nameMeta(finalSeqsOnClusters[bCov.first].seqBase_.name_);
                  nameMeta.addMeta("meanBaseCoverage", meanCoverage, true);
                  nameMeta.resetMetaInName(finalSeqsOnClusters[bCov.first].seqBase_.name_);
                }
                if (replaceKmerCoverage) {
                  bool allHaveReads = true;
                  for (const auto &clus: finalSeqsOnClusters) {
                    //when re-estimating coverage with all contigs, only the spanning contigs need reads when there are any;
                    //a non-spanning contig without reads keeps its k-mer estimate
                    if (reEstimateCoverageWithAllContigs && anySpanning &&
                        !MetaDataInName(clus.seqBase_.name_).getMeta<bool>("trimStatus")) {
                      continue;
                    }
                    if (!MetaDataInName(clus.seqBase_.name_).containsMeta("meanBaseCoverage")) {
                      allHaveReads = false;
                    }
                  }
                  if (allHaveReads) {
                    for (auto &clus: finalSeqsOnClusters) {
                      MetaDataInName nameMeta(clus.seqBase_.name_);
                      if (!nameMeta.containsMeta("meanBaseCoverage")) {
                        continue;
                      }
                      nameMeta.addMeta("kmerEstimatedPerBaseCoverage", nameMeta.getMeta("estimatedPerBaseCoverage"), true);
                      nameMeta.addMeta("estimatedPerBaseCoverage", nameMeta.getMeta("meanBaseCoverage"), true);
                      nameMeta.resetMetaInName(clus.seqBase_.name_);
                    }
                  } else if (!reDetermineReadCounts) {
                    finalSeqsOnClusters = finalSeqsBeforeReMapping;
                  }
                  logValue["coverageReEstimatedByMapping"] = allHaveReads;
                }
                //with --reDetermineReadCounts every contig gets meanBaseCoverage, 0 for a contig no read mapped to
                if (reDetermineReadCounts) {
                  for (auto &clus: finalSeqsOnClusters) {
                    MetaDataInName nameMeta(clus.seqBase_.name_);
                    if (!nameMeta.containsMeta("meanBaseCoverage")) {
                      nameMeta.addMeta("meanBaseCoverage", 0, true);
                      nameMeta.resetMetaInName(clus.seqBase_.name_);
                    }
                  }
                }
                Json::Value mapCounts;
                mapCounts["unmappable"] = njh::json::toJson(unmappable);
                mapCounts["indeterminate"] = njh::json::toJson(indeterminate);
                mapCounts["totalUniques"] = njh::json::toJson(totalUniques);
                mapCounts["multiMapping"] = njh::json::toJson(multiMapping);
                mapCounts["totalReadIn"] = njh::json::toJson(allReadInSamples.size());
                OutputStream mapCountsOut(OutOptions(njh::files::make_path(finalInfoRegionDir, "mapCounts.json")));
                mapCountsOut << mapCounts << std::endl;
                if (writeOutBaseCoveragePerSeq) {
                  OutOptions baseCoverageOutOpts(njh::files::make_path(finalInfoRegionDir, "baseCoverage.tab.txt"));
                  OutputStream baseCoverageOut(baseCoverageOutOpts);
                  baseCoverageOut << "name\tposition\tcoverage" << std::endl;
                  for (const auto &b: baseCoverrage) {
                    for (const auto &pos: b.second) {
                      double baseTotal = 0;
                      for (const auto &readWeight: pos.second) {
                        baseTotal += readWeight.second;
                      }
                      baseCoverageOut << finalSeqsOnClusters[nameKey[b.first]].seqBase_.name_
                                      << "\t" << pos.first
                                      << "\t" << baseTotal << std::endl;
                    }
                  }
                }
              }


              if (filterOnBaseCoverage) {
                uint32_t offCount = 0;
                for (auto &seq: finalSeqsOnClusters) {
                  MetaDataInName nameMeta(seq.seqBase_.name_);
                  if (filterOnBaseCoverage && nameMeta.getMeta<double>(coverageField) < baseCoverageCutOff) {
                    seq.seqBase_.on_ = false;
                  }
                  if (!seq.seqBase_.on_) {
                    ++offCount;
                  }
                }
                if (finalSeqsOnClusters.size() == offCount) {
                  std::stringstream ss;
                  ss << __PRETTY_FUNCTION__ << " error, no final seqs above mean base coverage cut off of "
                     << baseCoverageCutOff << "\n";
                  throw std::runtime_error{ss.str()};
                } else {
                  auto finalSeqBellowMeanBaseCovOpts = SeqIOOptions::genFastaOut(
                          njh::files::make_path(finalInfoRegionDir, "seqBelowCoverageCutOff.fasta"));
                  SeqOutput cutOffWriter(finalSeqBellowMeanBaseCovOpts);
                  std::vector<uint32_t> toBeRemoved;
                  for (const auto seqPos: iter::range(finalSeqsOnClusters.size())) {
                    const auto &seq = finalSeqsOnClusters[seqPos];
                    if (!seq.seqBase_.on_) {
                      cutOffWriter.openWrite(seq);
                      toBeRemoved.emplace_back(seqPos);
                    }
                  }
                  for (auto seqPos: iter::reversed(toBeRemoved)) {
                    finalSeqsOnClusters.erase(finalSeqsOnClusters.begin() + seqPos);
                  }
                }
              }
              // double totalMeanCoverage = 0;
              // double totalReadCnt = 0;
              for (auto &clus: finalSeqsOnClusters) {
                MetaDataInName metaName(clus.seqBase_.name_);
                // totalMeanCoverage += metaName.getMeta<double>(coverageField);
                // totalReadCnt += clus.seqBase_.cnt_;
              }
//									OutOptions outFinalInfoOpts(njh::files::make_path(finalInfoRegionDir,"finalOutputInfo.tab.txt"));
//									OutputStream outFinalInfo(outFinalInfoOpts);
//									outFinalInfo << "ReadName\treadCount\treadFraction\tlength\t"<< coverageField << "\tfractionByCoverage";
//									outFinalInfo << "\n";
              uint32_t count = 0;
              for (auto &clus: finalSeqsOnClusters) {
                MetaDataInName metaName(clus.seqBase_.name_);
                metaName.addMeta("length", len(clus), true);
                clus.seqBase_.name_ = regionName + "." + leftPadNumStr<uint32_t>(count, finalSeqsOnClusters.size()) +
                                      metaName.createMetaName();
                clus.updateName();
//										outFinalInfo << clus.seqBase_.name_
//												<< "\t" << clus.seqBase_.cnt_
//												<< "\t" << clus.seqBase_.cnt_/totalReadCnt
//												<< "\t" << len(clus)
//												<< "\t" << metaName.getMeta<double>(coverageField)
//												<< "\t" << metaName.getMeta<double>(coverageField)/totalMeanCoverage
//												<< "\n";
                ++count;
              }
              //when re-estimating coverage with all contigs, the non-spanning contigs (or all, see routeAllToPartial) go to partial/
              std::vector<cluster> partialFromFinal;
              if (reEstimateCoverageWithAllContigs && !noTrim) {
                std::vector<cluster> spanningSeqs;
                for (const auto &clus: finalSeqsOnClusters) {
                  if (!routeAllToPartial && MetaDataInName(clus.seqBase_.name_).getMeta<bool>("trimStatus")) {
                    spanningSeqs.emplace_back(clus);
                  } else {
                    partialFromFinal.emplace_back(clus);
                  }
                }
                finalSeqsOnClusters = spanningSeqs;
              }
              if (!partialFromFinal.empty()) {
                std::lock_guard<std::mutex> lock(allPartialWriterMut);
                allPartialWriter.write(partialFromFinal);
              }
              if (!nonSpanningSeqs.empty()) {
                std::lock_guard<std::mutex> lock(allPartialWriterMut);
                allPartialWriter.write(nonSpanningSeqs);
              }
              for (auto &reg: regInfo) {
                reg->uniqHaps_ = finalSeqsOnClusters.size();
                reg->infoCalled_ = !finalSeqsOnClusters.empty();
              }
              if (!finalSeqsOnClusters.empty()) {
                std::lock_guard<std::mutex> lock(allFinalWriterMut);
                allFinalWriter.write(finalSeqsOnClusters);
              }
//									auto finalSeqOpts = SeqIOOptions::genFastaOut(njh::files::make_path(finalInfoRegionDir,"finalOutput.fasta"));
//									SeqOutput::write(finalSeqsOnClusters, finalSeqOpts);
              //std::cout << __PRETTY_FUNCTION__ << " " << __LINE__ << std::endl;
            } else {
//									auto partialInfoRegionDir = njh::files::makeDir(partialDirectory, njh::files::MkdirPar(regionName));
              SeqInput originalSeqReader(outputOpts);
//									SeqOutput originalWriter(SeqIOOptions::genFastaOut(njh::files::make_path(partialInfoRegionDir, "output.fasta")));
              seqInfo seq;
              originalSeqReader.openIn();
//									originalWriter.openOut();

              std::vector<seqInfo> partialSeqs;
              while (originalSeqReader.readNextRead(seq)) {
                MetaDataInName seqMeta(seq.name_);
                seqMeta.addMeta("regionUID", regionName);
                seqMeta.addMeta("regionCoords", njh::conToStr(uidCoords, ","));
                seqMeta.resetMetaInName(seq.name_);
                partialSeqs.emplace_back(seq);
                //originalWriter.write(seq);
              }
              {
                std::lock_guard<std::mutex> lock(allPartialWriterMut);
                allPartialWriter.write(partialSeqs);
              }
              for (auto &reg: regInfo) {
                reg->uniqHaps_ = 0;
                reg->infoCalled_ = false;
              }
            }
          } else {
            //output file was there but was empty, nothing called
            for (auto &reg: regInfo) {
              reg->uniqHaps_ = 0;
              reg->infoCalled_ = false;
            }
          }
        } else {
          for (auto &reg: regInfo) {
            reg->uniqHaps_ = 0;
            reg->infoCalled_ = false;
          }
        }
      } catch (std::exception &e) {
//				std::cout << e.what() << std::endl;
        logValue["exception-" + regionName] = e.what();
        addRegionError(regionName, nullptr != dynamic_cast<const BamReadError *>(&e) ? "bamReadFailed" : "assemblyFailed", e.what());
        auto finalInfoRegionDir = njh::files::make_path(finalDirectory,
                                                        regionName);
        if (bfs::exists(finalInfoRegionDir)) {
          auto removal = njh::files::rmDirForceRetry(finalInfoRegionDir);
          if (!removal.removed_) {
            logValue["exception-" + regionName] = e.what() + std::string("\n") + njh::conToStr(removal.failures_, "\n");
            addRegionError(regionName, "cleanUpFailed", "couldn't remove " + finalInfoRegionDir.string() + ", " + njh::conToStr(removal.failures_, " | "));
          }
        }
      }
      //remove the temporary region directory, the region's results are already collected so a failure is recorded rather than thrown
      //(network file systems can briefly refuse to remove a directory, so the removal is retried)
      if (!keepTemporaryFiles && bfs::exists(regionDir)) {
        auto removal = njh::files::rmDirForceRetry(regionDir);
        if (!removal.removed_) {
          addRegionError(regionName, "cleanUpFailed", "couldn't remove " + regionDir.string() + ", " + njh::conToStr(removal.failures_, " | "));
        } else if (removal.attempts_ > 1) {
          logValue["cleanUpRetries"].append(njh::json::toJson("removed " + regionDir.string() + " after " + njh::conToStr(removal.failures_, " | ")));
        }
      }
      if (writeOutLogs) {
        jLog.addToLog(regionName, logValue);
      }
    }
  };


	if (masterPars.pFinderPars_.numThreads <= 1) {
		extractPathway(masterPars);
	} else {
		std::vector<std::thread> threads;
		for (uint32_t t = 0; t < masterPars.pFinderPars_.numThreads; ++t) {
			threads.emplace_back(std::thread(extractPathway, masterPars));
		}
		njh::concurrent::joinAllThreads(threads);
	}

	jLog.writeLog();
	allFinalWriter.closeOut();
	allPartialWriter.closeOut();

	//make a table of coi counts
	//make a table of bed6 plus the coi at that location and total read count

	//make a table that is basically a concatenation of the finalOutputInfo files
	//mkae a table of call rates
//	OutputStream finalTableOut(OutOptions(njh::files::make_path(finalDirectory, "allFinalTable.tab.txt")));



//	seqInfo seq;

	//collect meta fields
//	std::set<std::string> metaFields;
//	std::vector<uint32_t> readTotals;

//	for(const auto & regionName : regionNames){
//
//		auto finalOutputSeqFnp = njh::files::make_path(finalDirectory, regionName, "finalOutput.fasta");
//		if(bfs::exists(finalOutputSeqFnp)){
//			SeqInput finalReader(SeqIOOptions::genFastaIn(finalOutputSeqFnp));
//			finalReader.openIn();
//			while(finalReader.readNextRead(seq)){
//				allFinalWriter.write(seq);
//			}
//		}
//		auto partialOutputSeqFnp = njh::files::make_path(partialDirectory, regionName, "output.fasta");
//		if(bfs::exists(partialOutputSeqFnp)){
//			SeqInput partialReader(SeqIOOptions::genFastaIn(partialOutputSeqFnp));
//			partialReader.openIn();
//			while(partialReader.readNextRead(seq)){
//				allPartialWriter.write(seq);
//			}
//		}
//		auto finalOutputInfoFnp = njh::files::make_path(finalDirectory, regionName, "finalOutputInfo.tab.txt");
//		if(bfs::exists(finalOutputInfoFnp)){
//			table finalInfoTab(finalOutputInfoFnp, "\t", true);
//			uint32_t readTotal = 0;
//			for(const auto & row : finalInfoTab.content_){
//				readTotal += njh::lexical_cast<uint32_t>(row[finalInfoTab.getColPos("readCount")]);
//				MetaDataInName metaInReadName(row[finalInfoTab.getColPos("ReadName")]);
//				for(const auto & m : metaInReadName.meta_){
//					if("length" != m.first && coverageField != m.first){
//						metaFields.insert(m.first);
//					}
//				}
//			}
//			readTotals.emplace_back(readTotal);
//		}
//	}


	//auto readTotalMedian = vectorMedianRef(readTotals);
	std::unordered_map<uint32_t, std::uint32_t> coiCounts;


//	finalTableOut << "ReadName\treadCount\treadFraction\tlength\t" << coverageField << "\tfractionByCoverage\t" << njh::conToStr(metaFields, "\t") << "\n";
	for(const auto & regionName : regionNames){
//		auto finalOutputInfoFnp = njh::files::make_path(finalDirectory, regionName, "finalOutputInfo.tab.txt");
//		if(bfs::exists(finalOutputInfoFnp)){
//			table finalInfoTab(finalOutputInfoFnp, "\t", true);
//			//add to coi count
//			++coiCounts[finalInfoTab.nRow()];
//			//add to final table
//			uint32_t readTotal = 0;
//			for(const auto & row : finalInfoTab.content_){
//				finalTableOut << njh::conToStr(row, "\t");
//				readTotal += njh::lexical_cast<uint32_t>(row[finalInfoTab.getColPos("readCount")]);
//				//add meta
//				MetaDataInName metaInReadName(row[finalInfoTab.getColPos("ReadName")]);
//				for(const auto & field : metaFields){
//					finalTableOut << "\t" << (metaInReadName.containsMeta(field) ? metaInReadName.getMeta(field) : "NA");
//				}
//				finalTableOut << std::endl;
//			}
//			//output to called calledTableOut
//			for(auto & regInfo : regInfosByUID.at(regionName)){
//				regInfo->uniqHaps_ = finalInfoTab.nRow();
//				regInfo->infoCalled_ = true;
//			}
//		}else{
//			//output to bed coi file
//			//output to called calledTableOut
//			for(auto & regInfo : regInfosByUID.at(regionName)){
//				regInfo->uniqHaps_ = 0;
//				regInfo->infoCalled_ = false;
//			}
//			++coiCounts[0];
//		}

		//adjust per base coverage etc, probably not be the best way to do this

		uint32_t coverage{0};
		uint32_t multiMapCoverage{0};
		uint32_t totalReads{0};
		uint32_t totalFullySpanningReads{0};
		uint32_t totalPairedReads{0};
		uint32_t totalProperPairedReads{0};
		uint32_t totalOneMateUnmappedImproperPairs{0};
		for(const auto & regInfo : regInfosByUID.at(regionName)){
			coverage += regInfo->coverage_;
			multiMapCoverage += regInfo->multiMapCoverage_;
			totalReads += regInfo->totalReads_;
			totalFullySpanningReads += regInfo->totalFullySpanningReads_;
			totalPairedReads += regInfo->totalPairedReads_;
			totalProperPairedReads += regInfo->totalProperPairedReads_;
			totalOneMateUnmappedImproperPairs += regInfo->totalOneMateUnmappedImproperPairs_;
			++coiCounts[regInfo->uniqHaps_];
		}
		for(auto & regInfo : regInfosByUID.at(regionName)){
			regInfo->coverage_ = coverage;
			regInfo->multiMapCoverage_ = multiMapCoverage;
			regInfo->totalReads_ = totalReads;
			regInfo->totalFullySpanningReads_ = totalFullySpanningReads;
			regInfo->totalPairedReads_ = totalPairedReads;
			regInfo->totalProperPairedReads_ = totalProperPairedReads;
			regInfo->totalOneMateUnmappedImproperPairs_ = totalOneMateUnmappedImproperPairs;
		}
	}

	brInvestor.writeBasicInfoWithHapRes(regInfos, sampName, OutOptions(njh::files::make_path(finalDirectory, "basicInfoPerRegion.tab.txt")));

	{
		OutputStream coiTableOut(OutOptions(njh::files::make_path(finalDirectory, "coiCounts.tab.txt")));
		table coiCountsTab(coiCounts, VecStr{"coi", "count"});
		coiCountsTab.sortTable("coi", false);
		coiCountsTab.outPutContents(coiTableOut, "\t");
	}

	if(!keepTemporaryFiles){
		if(!keepRawCoverageFile){
			auto perBaseCovFnp = njh::files::make_path(finalDirectory, "perBaseCoveragePerRegion.bed");
			if(bfs::exists(perBaseCovFnp)){
				bfs::remove(perBaseCovFnp);
			}
		}

		//everything is written by now, so a directory that can't be removed is recorded rather than failing the run
		for(const auto & parentDir : std::vector<bfs::path>{finalDirectory, partialDirectory, masterPars.outputDir}){
			for(const auto & regionName : regionNames){
				auto regionDir = njh::files::make_path(parentDir,regionName);
				if(bfs::exists(regionDir)){
					auto removal = njh::files::rmDirForceRetry(regionDir);
					if(!removal.removed_){
						addRegionError(regionName, "cleanUpFailed", "couldn't remove " + regionDir.string() + ", " + njh::conToStr(removal.failures_, " | "));
					}
				}
			}
		}
	}
	{
		//one line per region error, header only when there were none
		njh::sort(regionErrors, [](const RegionError & e1, const RegionError & e2){
			return e1.region_ == e2.region_ ? e1.type_ < e2.type_ : e1.region_ < e2.region_;
		});
		OutOptions regionErrorsOpts(njh::files::make_path(masterPars.outputDir, "regionErrors.tab.txt"));
		regionErrorsOpts.overWriteFile_ = true;
		OutputStream regionErrorsOut(regionErrorsOpts);
		regionErrorsOut << "sample\tregion\ttype\tmessage" << "\n";
		for(const auto & regionError : regionErrors){
			regionErrorsOut << sampName
					<< "\t" << regionError.region_
					<< "\t" << regionError.type_
					<< "\t" << regionError.message_ << "\n";
		}
	}
	//these regions would otherwise look like they just didn't assemble, so fail to let the sample be run again
	const auto bamReadFailures = std::count_if(regionErrors.begin(), regionErrors.end(),
			[](const RegionError & regionError){ return "bamReadFailed" == regionError.type_; });
	if(bamReadFailures > 0){
		std::cerr << "PathWeaver error, failed to read " << bamReadFailures << " of " << regionNames.size() << " regions from "
				<< setUp.pars_.ioOptions_.firstName_.string() << ", see regionErrors.tab.txt" << std::endl;
		return 1;
	}
	return 0;
}



}  // namespace njhseq
