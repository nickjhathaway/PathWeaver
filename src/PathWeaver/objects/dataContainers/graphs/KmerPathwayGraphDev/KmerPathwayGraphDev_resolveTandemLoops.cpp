/*
 * KmerPathwayGraphDev_resolveTandemLoops.cpp
 *
 *  Copy number of tandem repeats with units longer than the kmer length. Such a repeat collapses into a loop,
 *
 *        left -> shared -> right
 *                |   ^
 *                v   |
 *                 back          (back is missing when the shared node points to itself)
 *
 *  and a strain with n passes through back has left, shared, n x (back, shared), right.
 *
 *  Reads are placed on the loop by position: the distance between two kmers in a read is the distance between them in the strain,
 *  so a read with kmers of both left and right gives n, and any other read gives a least number of passes.
 */


#include "KmerPathwayGraphDev.hpp"


namespace njhseq {

namespace {

using LoopNode = std::shared_ptr<KmerPathwayGraphDev::node>;
using LoopEdge = std::shared_ptr<KmerPathwayGraphDev::edge>;

//! a tandem repeat in the graph, lengths are the number of kmer starts in a node
struct TandemLoop {
	LoopNode shared_;
	LoopNode back_; //!< nullptr when shared points to itself
	std::vector<LoopEdge> lefts_;  //!< edges from the nodes before the repeat
	std::vector<LoopEdge> rights_; //!< edges to the nodes after the repeat
	LoopEdge intoBack_;
	LoopEdge outOfBack_;
	int64_t sharedLen_{0};
	int64_t unitLen_{0}; //!< shared + back
};

struct NodeHit {
	uint32_t node_;
	int64_t offset_;
};

//! where a read is on a loop, in bases from the first base of the first copy of shared
struct LoopWalk {
	uint32_t left_{std::numeric_limits<uint32_t>::max()};  //!< index in lefts_, max if the read doesn't reach one
	uint32_t right_{std::numeric_limits<uint32_t>::max()}; //!< index in rights_, max if the read doesn't reach one
	int64_t passes_{0}; //!< passes through back the read shows, all of the strain's when it has both left and right
	uint32_t hits_{0};  //!< kmers in shared or back
	int64_t readStartFromLeft_{0}; //!< start of the read, only with a left
	int64_t readEndFromRight_{0};  //!< end of the read relative to the first base of right, only with a right
	bool onLoop_{false};
	bool hasLeft() const { return std::numeric_limits<uint32_t>::max() != left_; }
	bool hasRight() const { return std::numeric_limits<uint32_t>::max() != right_; }
};

std::vector<LoopEdge> onEdges(const std::vector<LoopEdge> & edges){
	std::vector<LoopEdge> ret;
	std::copy_if(edges.begin(), edges.end(), std::back_inserter(ret), [](const LoopEdge & e){ return e->on_; });
	return ret;
}

std::vector<TandemLoop> findTandemLoops(const std::vector<LoopNode> & nodes, uint32_t klen, int64_t maxUnitLen){
	std::vector<TandemLoop> ret;
	for(const auto & n : nodes){
		if(!n->on_ || n->headCount() < 2 || n->tailCount() < 2){
			continue;
		}
		std::vector<TandemLoop> found;
		for(const auto & tail : onEdges(n->tailEdges_)){
			auto next = tail->tail_.lock();
			TandemLoop loop;
			loop.shared_ = n;
			loop.intoBack_ = tail;
			if(next == n){
				loop.outOfBack_ = tail;
			} else if(1 == next->headCount() && 1 == next->tailCount() && next->getFirstOnTailEdge()->tail_.lock() == n){
				loop.back_ = next;
				loop.outOfBack_ = next->getFirstOnTailEdge();
			} else {
				continue;
			}
			found.emplace_back(loop);
		}
		//two ways back are units that differ from each other, whose order isn't given by the number of passes
		if(1 != found.size()){
			continue;
		}
		auto & loop = found.front();
		for(const auto & e : onEdges(n->headEdges_)){
			if(e != loop.outOfBack_){
				loop.lefts_.emplace_back(e);
			}
		}
		for(const auto & e : onEdges(n->tailEdges_)){
			if(e != loop.intoBack_){
				loop.rights_.emplace_back(e);
			}
		}
		loop.sharedLen_ = n->k_.size() - klen + 1;
		loop.unitLen_ = loop.sharedLen_ + (nullptr == loop.back_ ? 0 : loop.back_->k_.size() - klen + 1);
		if(loop.unitLen_ <= maxUnitLen && !loop.lefts_.empty() && !loop.rights_.empty()){
			ret.emplace_back(loop);
		}
	}
	return ret;
}

//! nodes that can be reached from themselves, grouped by cycle (strongly connected components), each group is a set of node positions
std::vector<std::unordered_set<uint32_t>> findCycles(const std::vector<LoopNode> & nodes){
	auto reach = [&nodes](uint32_t start, bool forward){
		std::unordered_set<uint32_t> ret;
		std::vector<uint32_t> toDo{start};
		while(!toDo.empty()){
			const auto pos = toDo.back();
			toDo.pop_back();
			for(const auto & e : (forward ? nodes[pos]->tailEdges_ : nodes[pos]->headEdges_)){
				if(e->on_){
					const auto next = (forward ? e->tail_ : e->head_).lock()->nodeUid_;
					if(ret.emplace(next).second){
						toDo.emplace_back(next);
					}
				}
			}
		}
		return ret;
	};
	std::vector<std::unordered_set<uint32_t>> ret;
	std::unordered_set<uint32_t> inCycle;
	for(const auto pos : iter::range<uint32_t>(nodes.size())){
		//every way in or out of a cycle is at a node with more than one head or tail
		if(njh::in(pos, inCycle) || (nodes[pos]->headCount() < 2 && nodes[pos]->tailCount() < 2)){
			continue;
		}
		const auto after = reach(pos, true);
		if(!njh::in(pos, after)){
			continue;
		}
		const auto before = reach(pos, false);
		std::unordered_set<uint32_t> cycle;
		std::copy_if(after.begin(), after.end(), std::inserter(cycle, cycle.end()), [&before](uint32_t node){ return njh::in(node, before); });
		inCycle.insert(cycle.begin(), cycle.end());
		ret.emplace_back(cycle);
	}
	return ret;
}

/**@brief whether a read has the sequence next to the repeat and not another copy of the unit; they can differ by one base close to the repeat, where a
 * sequencing error turns one into the other, so the read has to have 2 of the bases that differ (or all when there are fewer) and more of them than not
 *
 * @param read the read
 * @param pos position in the read of the base next to the repeat, can be outside of the read
 * @param step -1 to go left from pos, 1 to go right
 * @param flank sequence next to the repeat, from the base at pos on in the direction of step
 * @param unit the same for when there is another copy
 */
bool hasFlank(const std::string & read, int64_t pos, int64_t step, const std::string & flank, const std::string & unit){
	const uint32_t maxCompare = 5;
	const uint32_t maxLen = std::min(flank.size(), unit.size());
	uint32_t differ = 0;
	uint32_t asFlank = 0;
	uint32_t asUnit = 0;
	uint32_t inRead = 0;
	for(uint32_t i = 0; i < maxLen && inRead < maxCompare; ++i, pos += step){
		if(flank[i] == unit[i]){
			continue;
		}
		++differ;
		if(pos < 0 || pos >= static_cast<int64_t>(read.size())){
			if((step < 0 && pos < 0) || (step > 0 && pos >= static_cast<int64_t>(read.size()))){
				//past the end of the read, any difference from here on isn't in it
				if(differ >= 2){
					break;
				}
			}
			continue;
		}
		++inRead;
		asFlank += read[pos] == flank[i] ? 1 : 0;
		asUnit += read[pos] == unit[i] ? 1 : 0;
	}
	//a flank that ends before it differs from the unit can't be told apart by single bases
	return asFlank >= std::min<uint32_t>(2, differ) && asFlank >= asUnit;
}

/**@brief the fraction of the reads on a loop that show at least a number of passes when that is the number of passes the strain has
 *
 * A read without the left end is placed from the first copy of shared it is in, so it shows fewer passes than it goes through.
 *
 * @param kmers number of kmers in the read
 * @param passes the number of passes
 */
double fractionShowingPasses(int64_t kmers, int64_t passes, int64_t sharedLen, int64_t unitLen){
	const int64_t repeatLen = sharedLen + passes * unitLen;
	const int64_t needed = (passes - 1) * unitLen + sharedLen; //position of the first kmer that shows this many passes
	uint32_t showing = 0;
	for(int64_t start = 1 - kmers; start < repeatLen; ++start){
		const int64_t last = std::min(start + kmers, repeatLen) - 1;
		showing += (start < 0 ? last : last - start + start % unitLen) >= needed ? 1 : 0;
	}
	return showing / static_cast<double>(repeatLen + kmers - 1);
}

double logNormalDensity(double x, double mean, double var){
	return -0.5 * std::log(var) - (x - mean) * (x - mean) / (2 * var);
}

} // namespace


bool KmerPathwayGraphDev::turnOffErrorBranchesInCycles(double frac){
	std::unordered_set<uint32_t> touched;
	for(const auto & cycle : findCycles(nodes_)){
		for(const auto pos : cycle){
			for(const auto * edges : {&nodes_[pos]->headEdges_, &nodes_[pos]->tailEdges_}){
				uint32_t most = 0;
				for(const auto & e : *edges){
					if(e->on_){
						most = std::max(most, e->cnt_);
					}
				}
				for(const auto & e : *edges){
					if(e->on_ && e->cnt_ < frac * most){
						e->on_ = false;
						touched.emplace(e->head_.lock()->nodeUid_);
						touched.emplace(e->tail_.lock()->nodeUid_);
					}
				}
			}
		}
	}
	if(touched.empty()){
		return false;
	}
	//an error branch is as long as the kmers with the error, take off what is left of it
	for(const auto pos : touched){
		const auto & n = nodes_[pos];
		if((n->headless() || n->tailless()) && n->k_.size() <= 2 * klen_){
			n->on_ = false;
		}
	}
	removeOffNodes();
	removeOffEdges();
	collapseSingleLinkedPaths();
	return true;
}


KmerPathwayGraphDev::TandemLoopsResult KmerPathwayGraphDev::resolveTandemLoops(const std::vector<PairedRead> & pairs,
		const std::vector<seqInfo> & singles, const TandemLoopsPars & pars){
	TandemLoopsResult ret;
	resetNodePositions();
	auto loops = findTandemLoops(nodes_, klen_, pars.maxUnitLen_);
	if(loops.empty()){
		//sequencing errors add branches to a loop, see if there is one without them
		if(findCycles(nodes_).empty()){
			return ret;
		}
		auto pruned = copyGraph();
		pruned.resetNodePositions();
		if(!pruned.turnOffErrorBranchesInCycles(pars.errorBranchFrac_) || findTandemLoops(pruned.nodes_, klen_, pars.maxUnitLen_).empty()){
			return ret;
		}
		nodes_ = pruned.nodes_;
		resetNodePositions();
		loops = findTandemLoops(nodes_, klen_, pars.maxUnitLen_);
	}
	//kmers found in one place only, a kmer can be in several places when nodes were made from expanded tandem repeats
	std::unordered_map<std::string, NodeHit> kmerPositions;
	{
		std::unordered_set<std::string> repeated;
		for(const auto pos : iter::range<uint32_t>(nodes_.size())){
			const auto & seq = nodes_[pos]->k_;
			for(uint32_t start = 0; start + klen_ <= seq.size(); ++start){
				auto k = seq.substr(start, klen_);
				if(!kmerPositions.emplace(k, NodeHit{pos, static_cast<int64_t>(start)}).second){
					repeated.emplace(std::move(k));
				}
			}
		}
		for(const auto & k : repeated){
			kmerPositions.erase(k);
		}
	}
	struct ReadHit {
		int64_t pos_;
		NodeHit hit_;
	};
	auto getHits = [this,&kmerPositions](const std::string & seq){
		std::vector<ReadHit> hits;
		for(uint32_t start = 0; start + klen_ <= seq.size(); ++start){
			auto search = kmerPositions.find(seq.substr(start, klen_));
			if(kmerPositions.end() != search){
				hits.emplace_back(ReadHit{static_cast<int64_t>(start), search->second});
			}
		}
		return hits;
	};
	//mates are on the same strand here, singles come after the pairs
	std::vector<std::vector<ReadHit>> readHits;
	std::vector<int64_t> readLens;
	for(const auto & p : pairs){
		readHits.emplace_back(getHits(p.seqBase_.seq_));
		readLens.emplace_back(p.seqBase_.seq_.size());
		readHits.emplace_back(getHits(p.mateSeqBase_.seq_));
		readLens.emplace_back(p.mateSeqBase_.seq_.size());
	}
	for(const auto & s : singles){
		readHits.emplace_back(getHits(s.seq_));
		readLens.emplace_back(s.seq_.size());
	}
	auto readSeq = [&pairs,&singles](uint64_t readPos) -> const std::string & {
		if(readPos < pairs.size() * 2){
			return 0 == readPos % 2 ? pairs[readPos/2].seqBase_.seq_ : pairs[readPos/2].mateSeqBase_.seq_;
		}
		return singles[readPos - pairs.size() * 2].seq_;
	};

	for(const auto & loop : loops){
		TandemLoopInfo info;
		info.unitLen_ = loop.unitLen_;
		info.sharedLen_ = loop.shared_->k_.size();
		std::unordered_map<uint32_t, uint32_t> leftPos;
		std::unordered_map<uint32_t, uint32_t> rightPos;
		for(const auto pos : iter::range<uint32_t>(loop.lefts_.size())){
			leftPos[loop.lefts_[pos]->head_.lock()->nodeUid_] = pos;
		}
		for(const auto pos : iter::range<uint32_t>(loop.rights_.size())){
			rightPos[loop.rights_[pos]->tail_.lock()->nodeUid_] = pos;
		}
		//what is next to the first and last copy of shared, outwards, and what would be there with another copy
		std::vector<std::string> leftFlanks;
		std::vector<std::string> rightFlanks;
		for(const auto & e : loop.lefts_){
			const auto & seq = e->head_.lock()->k_;
			leftFlanks.emplace_back(seq.rbegin() + klen_ - 1, seq.rend());
		}
		for(const auto & e : loop.rights_){
			rightFlanks.emplace_back(e->tail_.lock()->k_.substr(klen_ - 1));
		}
		std::string unitLeft;
		std::string unitRight;
		{
			const auto & shared = loop.shared_->k_;
			const std::string unit = nullptr == loop.back_ ? shared : shared + loop.back_->k_.substr(klen_ - 1);
			unitLeft = std::string(unit.rbegin() + klen_ - 1, unit.rend());
			unitRight = nullptr == loop.back_ ? shared.substr(klen_ - 1) : loop.back_->k_.substr(klen_ - 1) + shared.substr(klen_ - 1);
		}
		std::vector<LoopWalk> walks(readHits.size());
		for(const auto readPos : iter::range(readHits.size())){
			auto & walk = walks[readPos];
			int64_t previousPos = 0;
			int64_t previousPhase = 0;
			int64_t fromStart = 0; //position in the repeat, from the first copy of shared the read is in
			bool consistent = true;
			for(const auto & hit : readHits[readPos]){
				const auto node = hit.hit_.node_;
				if(njh::in(node, leftPos)){
					if(walk.onLoop_ || walk.hasRight()){
						consistent = false;
						break;
					}
					walk.left_ = leftPos[node];
					const int64_t leftLen = loop.lefts_[walk.left_]->head_.lock()->k_.size() - klen_ + 1;
					previousPhase = hit.hit_.offset_ - leftLen; //negative
					walk.readStartFromLeft_ = previousPhase - hit.pos_;
				} else if(node == loop.shared_->nodeUid_ || (nullptr != loop.back_ && node == loop.back_->nodeUid_)){
					if(walk.hasRight()){
						consistent = false;
						break;
					}
					const int64_t phase = hit.hit_.offset_ + (node == loop.shared_->nodeUid_ ? 0 : loop.sharedLen_);
					if(!walk.onLoop_ && !walk.hasLeft()){
						fromStart = phase;
					} else {
						fromStart = walk.onLoop_ ? fromStart + hit.pos_ - previousPos : previousPhase + hit.pos_ - previousPos;
						if(fromStart < 0 || fromStart % loop.unitLen_ != phase){
							consistent = false;
							break;
						}
					}
					walk.onLoop_ = true;
					++walk.hits_;
				} else if(njh::in(node, rightPos)){
					const int64_t rightStart = walk.onLoop_ ? fromStart + hit.pos_ - previousPos - hit.hit_.offset_ :
							previousPhase + hit.pos_ - previousPos - hit.hit_.offset_;
					if(walk.hasRight()){
						previousPos = hit.pos_;
						continue;
					}
					walk.right_ = rightPos[node];
					walk.readEndFromRight_ = hit.hit_.offset_ - hit.pos_ + readLens[readPos];
					if(walk.onLoop_ || walk.hasLeft()){
						if(rightStart < loop.sharedLen_ || 0 != (rightStart - loop.sharedLen_) % loop.unitLen_){
							consistent = false;
							break;
						}
						//kmers after the repeat start where the last copy of shared ends
						walk.passes_ = (rightStart - loop.sharedLen_)/loop.unitLen_;
					}
				} else if(walk.onLoop_ || walk.hasLeft()){
					//in another part of the graph
					break;
				}
				previousPos = hit.pos_;
			}
			if(!consistent || (!walk.onLoop_ && !(walk.hasLeft() && walk.hasRight()))){
				const bool leftOnly = consistent && walk.hasLeft();
				const bool rightOnly = consistent && walk.hasRight();
				if(!leftOnly && !rightOnly){
					walk = LoopWalk{};
				}
				continue;
			}
			if(!walk.hasRight()){
				//being in back at all means the strain goes through it
				const int64_t last = fromStart;
				walk.passes_ = last / loop.unitLen_ + (last % loop.unitLen_ >= loop.sharedLen_ ? 1 : 0);
			}
		}
		//without its flank a read still shows its least number of passes
		for(const auto readPos : iter::range(walks.size())){
			auto & walk = walks[readPos];
			if(walk.hasLeft() && !hasFlank(readSeq(readPos), -walk.readStartFromLeft_ - 1, -1, leftFlanks[walk.left_], unitLeft)){
				walk.left_ = std::numeric_limits<uint32_t>::max();
			}
			if(walk.hasRight() && !hasFlank(readSeq(readPos), readLens[readPos] - walk.readEndFromRight_ + klen_ - 1, 1, rightFlanks[walk.right_], unitRight)){
				walk.right_ = std::numeric_limits<uint32_t>::max();
			}
		}
		//reads with both ends give the copy number
		std::map<std::pair<uint32_t,uint32_t>, std::map<int64_t, std::vector<uint64_t>>> spanning;
		std::map<int64_t, uint32_t> leastPasses;
		std::vector<std::vector<int64_t>> leftReach(loop.lefts_.size());
		std::vector<std::vector<int64_t>> rightReach(loop.rights_.size());
		uint32_t spanningTotal = 0;
		for(const auto readPos : iter::range(walks.size())){
			const auto & walk = walks[readPos];
			if(walk.hasLeft() && walk.hasRight()){
				spanning[std::make_pair(walk.left_, walk.right_)][walk.passes_].emplace_back(readPos);
				++spanningTotal;
			} else if(walk.onLoop_){
				++leastPasses[walk.passes_];
				if(walk.hasLeft()){
					leftReach[walk.left_].emplace_back(walk.passes_);
				} else if(walk.hasRight()){
					rightReach[walk.right_].emplace_back(walk.passes_);
				}
			}
		}
		struct Allele {
			uint32_t left_;
			uint32_t right_;
			int64_t passes_;
			std::vector<uint64_t> reads_;
		};
		std::vector<Allele> alleles;
		int64_t longestSpanned = -1;
		for(const auto & ends : spanning){
			for(const auto & passes : ends.second){
				info.spanning_[passes.first] += passes.second.size();
				if(passes.second.size() >= pars.minReads_ && passes.second.size() >= pars.minFrac_ * spanningTotal){
					alleles.emplace_back(Allele{ends.first.first, ends.first.second, passes.first, passes.second});
					longestSpanned = std::max(longestSpanned, passes.first);
				}
			}
		}
		//the most passes enough reads show, chimeric reads and reads with errors can show more than there are, so besides minReads_ it takes
		//minFrac_ of the reads that would show it if all the strains had that many
		int64_t least = 0;
		{
			std::map<int64_t, uint32_t> loopReadKmers; //number of kmers in the reads on the loop
			for(const auto readPos : iter::range(walks.size())){
				if(walks[readPos].onLoop_){
					++loopReadKmers[readLens[readPos] - klen_ + 1];
				}
			}
			uint32_t reads = 0;
			for(const auto & passes : iter::reversed(leastPasses)){
				reads += passes.second;
				if(0 == passes.first || reads < pars.minReads_){
					continue;
				}
				double expected = 0;
				for(const auto & kmers : loopReadKmers){
					expected += kmers.second * fractionShowingPasses(kmers.first, passes.first, loop.sharedLen_, loop.unitLen_);
				}
				info.leastExpected_[passes.first] = expected;
				if(reads >= pars.minFrac_ * expected){
					least = passes.first;
					break;
				}
			}
			for(const auto & passes : leastPasses){
				info.least_[passes.first] = passes.second;
			}
		}
		info.leastPasses_ = least;
		bool unresolved = alleles.empty() || least > longestSpanned;
		if(alleles.empty() && 1 == loop.lefts_.size() && 1 == loop.rights_.size()){
			//one way in and one way out and no read is long enough, compare copy numbers by depth and, when the fragment sizes are known, by the distance between mates
			const auto left = loop.lefts_.front()->head_.lock();
			const auto right = loop.rights_.front()->tail_.lock();
			const int64_t flankMax = 500;
			const int64_t leftLen = left->k_.size() - klen_ + 1;
			const int64_t rightLen = right->k_.size() - klen_ + 1;
			double loopHits = 0, loopReads = 0, flankHits = 0, flankReads = 0;
			std::vector<std::pair<int64_t,int64_t>> acrossPairs; //start before the repeat, end after it
			for(const auto readPos : iter::range(readHits.size())){
				uint32_t inLoop = 0;
				uint32_t inFlank = 0;
				for(const auto & hit : readHits[readPos]){
					const auto node = hit.hit_.node_;
					if(node == loop.shared_->nodeUid_ || (nullptr != loop.back_ && node == loop.back_->nodeUid_)){
						++inLoop;
					} else if((node == left->nodeUid_ && hit.hit_.offset_ >= leftLen - flankMax) || (node == right->nodeUid_ && hit.hit_.offset_ < flankMax)){
						++inFlank;
					}
				}
				loopHits += inLoop;
				loopReads += inLoop > 0 ? 1 : 0;
				flankHits += inFlank;
				flankReads += inFlank > 0 ? 1 : 0;
			}
			for(uint64_t pair = 0; pair < pairs.size(); ++pair){
				const auto & first = walks[pair * 2];
				const auto & second = walks[pair * 2 + 1];
				const auto & before = first.hasLeft() ? first : second;
				const auto & after = first.hasLeft() ? second : first;
				if(before.hasLeft() && !before.hasRight() && after.hasRight() && !after.hasLeft()){
					acrossPairs.emplace_back(before.readStartFromLeft_, after.readEndFromRight_);
				}
			}
			const double flankPositions = std::min(flankMax, leftLen) + std::min(flankMax, rightLen);
			const double depth = flankHits / flankPositions;
			info.depth_ = depth;
			info.acrossPairs_ = acrossPairs.size();
			const int64_t backLen = loop.unitLen_ - loop.sharedLen_;
			info.depthPasses_ = depth > 0 ? (loopHits / depth - loop.sharedLen_) / (loop.sharedLen_ + backLen) : 0;
			if(depth > 0 && loopReads > 0 && flankReads > 0){
				//kmers of one read aren't independent, so count in reads
				const double hitsPerRead = loopHits / loopReads;
				const double flankVar = 1.0 / flankReads;
				//fragments are drawn from a normal distribution, with 1% of any size up to fragMax
				const int64_t fragMax = 3000;
				const bool useFrags = pars.fragmentSizeMean_ > 0 && pars.fragmentSizeSd_ > 0;
				auto fragDensity = [&pars](int64_t size){
					const double z = (size - pars.fragmentSizeMean_) / pars.fragmentSizeSd_;
					return 0.99 * std::exp(-0.5 * z * z) / (pars.fragmentSizeSd_ * std::sqrt(2 * M_PI)) + (size > 0 && size <= fragMax ? 0.01 / fragMax : 0);
				};
				const int64_t first = std::max<int64_t>(1, least);
				const int64_t last = std::max<int64_t>(first + 3, std::ceil(info.depthPasses_ * 2) + 3);
				std::vector<std::pair<double,int64_t>> scores;
				for(int64_t passes = first; passes <= last; ++passes){
					const double expected = depth * (loop.sharedLen_ * (passes + 1) + backLen * passes) / hitsPerRead;
					const double var = expected + expected * expected * (flankVar + pars.depthCv_ * pars.depthCv_);
					double score = logNormalDensity(loopReads, expected, var);
					if(useFrags){
						//a pair is across the repeat when its mates have a kmer on each side
						const int64_t needed = loop.sharedLen_ + passes * loop.unitLen_ + klen_;
						double norm = 0;
						for(int64_t size = needed + 1; size <= fragMax; ++size){
							norm += fragDensity(size) * (size - needed);
						}
						for(const auto & p : acrossPairs){
							const int64_t size = loop.sharedLen_ + passes * loop.unitLen_ + p.second - p.first;
							score += std::log(std::max(fragDensity(size), 1e-12) * std::max<int64_t>(1, size - needed) / std::max(norm, 1e-12));
						}
					}
					scores.emplace_back(score, passes);
				}
				std::sort(scores.rbegin(), scores.rend());
				info.estimatedPasses_ = scores[0].second;
				info.estimateLogDiff_ = scores[0].first - scores[1].first;
				if(info.estimateLogDiff_ >= pars.minLogDiff_){
					alleles.emplace_back(Allele{0, 0, scores[0].second, {}});
					info.byEstimate_ = true;
					unresolved = false;
				}
			}
		}
		//replace the loop
		const auto chainSeq = [this,&loop](int64_t passes){
			std::string seq = loop.shared_->k_;
			for(int64_t pass = 0; pass < passes; ++pass){
				if(nullptr != loop.back_){
					seq.append(loop.back_->k_.substr(klen_ - 1));
				}
				seq.append(loop.shared_->k_.substr(klen_ - 1));
			}
			return seq;
		};
		auto loopNames = loop.shared_->inReadNamesIdx_;
		if(nullptr != loop.back_){
			loopNames.insert(loop.back_->inReadNamesIdx_.begin(), loop.back_->inReadNamesIdx_.end());
		}
		const uint32_t loopCnt = loop.shared_->cnt_ + (nullptr == loop.back_ ? 0 : loop.back_->cnt_);
		std::unordered_map<std::string, uint32_t> nameIdxs; //of the first name of each read
		for(const auto idx : iter::range<uint32_t>(readNames_.size())){
			nameIdxs.emplace(readNames_[idx], idx);
		}
		auto addNode = [this,&loopCnt](const std::string & seq, const std::unordered_set<uint32_t> & names){
			auto n = std::make_shared<node>(seq, loopCnt, klen_);
			n->inReadNamesIdx_ = names;
			nodes_.emplace_back(n);
			return n;
		};
		auto link = [](const LoopNode & head, const LoopNode & tail, uint32_t cnt, const std::unordered_set<uint32_t> & names){
			auto e = std::make_shared<edge>(head, tail, cnt, names);
			head->addTail(e);
			tail->addHead(e);
		};
		for(const auto & allele : alleles){
			const auto & in = loop.lefts_[allele.left_];
			const auto & out = loop.rights_[allele.right_];
			if(1 == alleles.size() && !unresolved){
				auto n = addNode(chainSeq(allele.passes_), loopNames);
				link(in->head_.lock(), n, in->cnt_, in->inReadNamesIdx_);
				link(n, out->tail_.lock(), out->cnt_, out->inReadNamesIdx_);
			} else {
				std::unordered_set<uint32_t> names;
				for(const auto readPos : allele.reads_){
					const std::string name = readPos < pairs.size() * 2 ? pairs[readPos/2].seqBase_.name_ : singles[readPos - pairs.size() * 2].name_;
					auto search = nameIdxs.find(name);
					if(nameIdxs.end() != search){
						names.emplace(search->second);
					}
				}
				auto n = addNode(chainSeq(allele.passes_), names);
				link(in->head_.lock(), n, allele.reads_.size(), names);
				link(n, out->tail_.lock(), allele.reads_.size(), names);
			}
			info.passes_.emplace_back(allele.passes_);
		}
		const int64_t mostShown = std::max(least, longestSpanned);
		auto reach = [&pars,&mostShown](std::vector<int64_t> passes){
			//the most passes minReads_ reads show, up to what the reads of both sides support, 0 is the copy of shared next to the end
			if(passes.size() < pars.minReads_){
				return static_cast<int64_t>(0);
			}
			std::sort(passes.rbegin(), passes.rend());
			return std::min(passes[pars.minReads_ - 1], mostShown);
		};
		if(unresolved){
			//keep what the reads show on each side
			for(const auto pos : iter::range(loop.lefts_.size())){
				const auto & e = loop.lefts_[pos];
				link(e->head_.lock(), addNode(chainSeq(reach(leftReach[pos])), loopNames), e->cnt_, e->inReadNamesIdx_);
			}
			for(const auto pos : iter::range(loop.rights_.size())){
				const auto & e = loop.rights_[pos];
				link(addNode(chainSeq(reach(rightReach[pos])), loopNames), e->tail_.lock(), e->cnt_, e->inReadNamesIdx_);
			}
		}
		info.unresolved_ = unresolved;
		loop.shared_->on_ = false;
		if(nullptr != loop.back_){
			loop.back_->on_ = false;
		}
		ret.loops_.emplace_back(info);
		//nodes have new positions after this, the hits are by position, so the next loop is for the next call
		removeOffNodes();
		removeOffEdges();
		break;
	}
	ret.moreToDo_ = loops.size() > 1;
	return ret;
}

Json::Value KmerPathwayGraphDev::TandemLoopInfo::toJson() const {
	Json::Value ret;
	ret["unitLen"] = njh::json::toJson(unitLen_);
	ret["sharedLen"] = njh::json::toJson(sharedLen_);
	for(const auto & s : spanning_){
		ret["spanningReads"][njh::pasteAsStr(s.first)] = s.second;
	}
	for(const auto & s : least_){
		ret["otherReadsLeastPasses"][njh::pasteAsStr(s.first)] = s.second;
	}
	for(const auto & s : leastExpected_){
		ret["leastPassesExpectedReads"][njh::pasteAsStr(s.first)] = s.second;
	}
	ret["leastPasses"] = njh::json::toJson(leastPasses_);
	ret["passes"] = njh::json::toJson(passes_);
	ret["depth"] = depth_;
	ret["depthPasses"] = depthPasses_;
	ret["acrossPairs"] = acrossPairs_;
	ret["estimatedPasses"] = njh::json::toJson(estimatedPasses_);
	ret["estimateLogDiff"] = estimateLogDiff_;
	ret["byEstimate"] = byEstimate_;
	ret["unresolved"] = unresolved_;
	return ret;
}

}  // namespace njhseq
