/*
 * KmerPathwayGraphDev_relativePruning.cpp
 *
 *  Pruning of low branches relative to their siblings, for inputs with a wide spread of depth (e.g. RNA-seq)
 */


#include "KmerPathwayGraphDev.hpp"


namespace njhseq {

namespace {

//! direction-agnostic access so tips/bubbles are found the same way going forward (tails) and backward (heads)
struct WalkDir {
	bool forward_;
	const std::vector<std::shared_ptr<KmerPathwayGraphDev::edge>> & out(const KmerPathwayGraphDev::node & n) const {
		return forward_ ? n.tailEdges_ : n.headEdges_;
	}
	const std::vector<std::shared_ptr<KmerPathwayGraphDev::edge>> & in(const KmerPathwayGraphDev::node & n) const {
		return forward_ ? n.headEdges_ : n.tailEdges_;
	}
	std::shared_ptr<KmerPathwayGraphDev::node> next(const KmerPathwayGraphDev::edge & e) const {
		return forward_ ? e.tail_.lock() : e.head_.lock();
	}
};

uint32_t countOn(const std::vector<std::shared_ptr<KmerPathwayGraphDev::edge>> & edges){
	return std::count_if(edges.begin(), edges.end(), [](const auto & e){ return e->on_; });
}

std::shared_ptr<KmerPathwayGraphDev::edge> maxOn(const std::vector<std::shared_ptr<KmerPathwayGraphDev::edge>> & edges){
	std::shared_ptr<KmerPathwayGraphDev::edge> best;
	for(const auto & e : edges){
		if(e->on_ && (nullptr == best || e->cnt_ > best->cnt_)){
			best = e;
		}
	}
	return best;
}

struct Arm {
	std::vector<std::shared_ptr<KmerPathwayGraphDev::edge>> edges_;
	std::vector<std::shared_ptr<KmerPathwayGraphDev::node>> interior_; //!< nodes that belong only to the arm
	bool errorSized_ = false;
};

//! union-find over arm indices, so a bubble arm found from both of its ends counts once
struct ArmSets {
	std::vector<uint32_t> parent_;
	uint32_t add(){
		parent_.emplace_back(parent_.size());
		return parent_.back();
	}
	uint32_t find(uint32_t x){
		while(parent_[x] != x){
			parent_[x] = parent_[parent_[x]];
			x = parent_[x];
		}
		return x;
	}
	void join(uint32_t a, uint32_t b){
		parent_[find(a)] = find(b);
	}
};

}  // namespace

KmerPathwayGraphDev::RelativePruneResult KmerPathwayGraphDev::turnOffLowRelativeBranches(double ratio, uint32_t maxBranchLen,
		uint32_t minLinkedPairs, double minLinkedFrac){
	RelativePruneResult ret;
	if(ratio <= 0){
		return ret;
	}
	// read index -> pair index (the second mate is threaded right after the first, named <first>_mate)
	std::vector<uint32_t> pairOf(readNames_.size());
	for(uint32_t idx = 0; idx < readNames_.size(); ++idx){
		pairOf[idx] = idx;
		if(idx > 0 && njh::endsWith(readNames_[idx], "_mate") && readNames_[idx] == readNames_[idx - 1] + "_mate"){
			pairOf[idx] = pairOf[idx - 1];
		}
	}

	std::vector<Arm> arms;
	for(const auto & n : nodes_){
		if(!n->on_){
			continue;
		}
		for(const bool forward : {true, false}){
			WalkDir dir{forward};
			if(countOn(dir.out(*n)) < 2){
				continue;
			}
			const auto maxSib = maxOn(dir.out(*n))->cnt_;
			for(const auto & low : dir.out(*n)){
				if(!low->on_ || low->cnt_ >= ratio * maxSib){
					continue;
				}
				// nodes the other siblings reach, to tell a bubble (rejoins one of them) from a divergent branch
				std::unordered_set<const node *> reach;
				for(const auto & sib : dir.out(*n)){
					if(!sib->on_ || sib == low){
						continue;
					}
					auto cur = dir.next(*sib);
					for(uint32_t step = 0; step <= maxBranchLen && nullptr != cur; ++step){
						if(!reach.emplace(cur.get()).second){
							break;
						}
						auto nextEdge = maxOn(dir.out(*cur));
						cur = nullptr == nextEdge ? nullptr : dir.next(*nextEdge);
					}
				}
				Arm arm;
				arm.edges_.emplace_back(low);
				auto cur = dir.next(*low);
				for(uint32_t len = 1; ; ++len){
					if(reach.count(cur.get())){
						arm.errorSized_ = true; // bubble
						break;
					}
					// only simple arms: anything joining or splitting inside is left alone
					if(countOn(dir.in(*cur)) > 1 || countOn(dir.out(*cur)) > 1 || len >= maxBranchLen){
						break;
					}
					arm.interior_.emplace_back(cur);
					if(0 == countOn(dir.out(*cur))){
						arm.errorSized_ = true; // tip
						break;
					}
					auto nextEdge = maxOn(dir.out(*cur));
					arm.edges_.emplace_back(nextEdge);
					cur = dir.next(*nextEdge);
				}
				arms.emplace_back(std::move(arm));
			}
		}
	}

	// group arms sharing an edge, and record which arm groups each read pair supports
	ArmSets sets;
	std::unordered_map<const edge *, uint32_t> armOfEdge;
	for(uint32_t armIdx = 0; armIdx < arms.size(); ++armIdx){
		sets.add();
		for(const auto & e : arms[armIdx].edges_){
			auto it = armOfEdge.find(e.get());
			if(armOfEdge.end() == it){
				armOfEdge.emplace(e.get(), armIdx);
			}else{
				sets.join(armIdx, it->second);
			}
		}
	}
	std::unordered_map<uint32_t, std::unordered_set<uint32_t>> pairsOfGroup;
	std::unordered_map<uint32_t, std::unordered_set<uint32_t>> groupsOfPair;
	for(uint32_t armIdx = 0; armIdx < arms.size(); ++armIdx){
		const auto group = sets.find(armIdx);
		for(const auto & e : arms[armIdx].edges_){
			for(const auto readIdx : e->inReadNamesIdx_){
				pairsOfGroup[group].emplace(pairOf[readIdx]);
				groupsOfPair[pairOf[readIdx]].emplace(group);
			}
		}
	}

	std::unordered_set<uint32_t> decided;
	std::unordered_set<uint32_t> pruneGroups;
	for(uint32_t armIdx = 0; armIdx < arms.size(); ++armIdx){
		const auto group = sets.find(armIdx);
		if(!arms[armIdx].errorSized_ || !decided.emplace(group).second){
			continue;
		}
		++ret.candidates_;
		const auto & pairs = pairsOfGroup[group];
		uint32_t linked = std::count_if(pairs.begin(), pairs.end(),
				[&groupsOfPair](uint32_t p){ return groupsOfPair[p].size() > 1; });
		if(linked >= minLinkedPairs && linked >= minLinkedFrac * pairs.size()){
			++ret.keptByReads_;
		}else{
			pruneGroups.emplace(group);
		}
	}
	for(uint32_t armIdx = 0; armIdx < arms.size(); ++armIdx){
		// a group is pruned only if every arm in it is error-sized
		if(!arms[armIdx].errorSized_){
			pruneGroups.erase(sets.find(armIdx));
		}
	}
	for(uint32_t armIdx = 0; armIdx < arms.size(); ++armIdx){
		if(!pruneGroups.count(sets.find(armIdx))){
			continue;
		}
		for(const auto & e : arms[armIdx].edges_){
			e->on_ = false;
		}
		for(const auto & interior : arms[armIdx].interior_){
			interior->on_ = false;
		}
	}
	ret.pruned_ = pruneGroups.size();
	return ret;
}

}  // namespace njhseq
