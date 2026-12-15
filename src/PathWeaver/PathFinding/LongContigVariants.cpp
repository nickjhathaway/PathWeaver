/*
 * LongContigVariants.cpp
 *
 *  Created on: Dec 15, 2026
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

#include "LongContigVariants.hpp"

namespace njhseq {

namespace {

constexpr uint32_t repeated = std::numeric_limits<uint32_t>::max();

std::unordered_map<std::string, uint32_t> kmerPositions(const std::string & seq, uint32_t klen){
	std::unordered_map<std::string, uint32_t> ret;
	for(uint32_t pos = 0; pos + klen <= seq.size(); ++pos){
		const auto added = ret.emplace(seq.substr(pos, klen), pos);
		if(!added.second){
			added.first->second = repeated;
		}
	}
	return ret;
}

//the most matches that are in the same order in both contigs (longest increasing run of the second position)
std::vector<std::pair<uint32_t, uint32_t>> inOrder(const std::vector<std::pair<uint32_t, uint32_t>> & matches){
	std::vector<uint32_t> ends;
	std::vector<int64_t> previous(matches.size(), -1);
	for(uint32_t pos = 0; pos < matches.size(); ++pos){
		const auto place = std::lower_bound(ends.begin(), ends.end(), matches[pos].second,
				[&matches](uint32_t end, uint32_t value){ return matches[end].second < value; });
		if(place != ends.begin()){
			previous[pos] = *std::prev(place);
		}
		if(place == ends.end()){
			ends.emplace_back(pos);
		}else{
			*place = pos;
		}
	}
	std::vector<std::pair<uint32_t, uint32_t>> ret;
	for(int64_t pos = ends.empty() ? -1 : static_cast<int64_t>(ends.back()); pos >= 0; pos = previous[pos]){
		ret.emplace_back(matches[pos]);
	}
	std::reverse(ret.begin(), ret.end());
	return ret;
}

}  // namespace

void LongContigVariants::addMismatches(refVariants & ref, const seqInfo & other, aligner & alignerObj, const Pars & pars){
	const auto & refSeq = ref.seqBase_;
	variant var(other);
	auto addStretch = [&](uint32_t refStart, uint32_t refLen, uint32_t otherStart, uint32_t otherLen){
		if(0 == refLen || 0 == otherLen || refLen > pars.maxStretch_ || otherLen > pars.maxStretch_){
			return;
		}
		alignerObj.alignRegGlobal(refSeq.getSubRead(refStart, refLen), other.getSubRead(otherStart, otherLen));
		const auto & refAln = alignerObj.alignObjectA_.seqBase_.seq_;
		const auto & otherAln = alignerObj.alignObjectB_.seqBase_.seq_;
		uint32_t refPos = refStart;
		uint32_t otherPos = otherStart;
		for(size_t pos = 0; pos < refAln.size(); ++pos){
			const bool refBase = '-' != refAln[pos];
			const bool otherBase = '-' != otherAln[pos];
			if(refBase && otherBase && refAln[pos] != otherAln[pos]){
				var.mismatches_.emplace(refPos, mismatch(refAln[pos], refSeq.qual_[refPos], {}, {}, refPos,
						otherAln[pos], other.qual_[otherPos], {}, {}, otherPos, 0, 0));
			}
			refPos += refBase;
			otherPos += otherBase;
		}
	};

	const auto refKmers = kmerPositions(refSeq.seq_, pars.anchorLen_);
	const auto otherKmers = kmerPositions(other.seq_, pars.anchorLen_);
	std::vector<std::pair<uint32_t, uint32_t>> matches;
	for(const auto & kmer : refKmers){
		if(repeated == kmer.second){
			continue;
		}
		const auto search = otherKmers.find(kmer.first);
		if(search != otherKmers.end() && repeated != search->second){
			matches.emplace_back(kmer.second, search->second);
		}
	}
	njh::sort(matches);
	matches = inOrder(matches);
	if(!matches.empty()){
		//before the first match only as much as both contigs have
		const uint32_t before = std::min(matches.front().first, matches.front().second);
		addStretch(matches.front().first - before, before, matches.front().second - before, before);
		uint32_t refEnd = matches.front().first + pars.anchorLen_;
		uint32_t otherEnd = matches.front().second + pars.anchorLen_;
		for(const auto & match : matches){
			const bool sameDiagonal = static_cast<int64_t>(match.first) - match.second == static_cast<int64_t>(refEnd) - otherEnd;
			if(match.first < refEnd || match.second < otherEnd){
				//overlaps what's already matched, extends it when nothing was inserted or deleted in between
				if(sameDiagonal){
					refEnd = match.first + pars.anchorLen_;
					otherEnd = match.second + pars.anchorLen_;
				}
				continue;
			}
			addStretch(refEnd, match.first - refEnd, otherEnd, match.second - otherEnd);
			refEnd = match.first + pars.anchorLen_;
			otherEnd = match.second + pars.anchorLen_;
		}
		const uint32_t after = std::min<uint32_t>(refSeq.seq_.size() - refEnd, other.seq_.size() - otherEnd);
		addStretch(refEnd, after, otherEnd, after);
	}
	ref.variants_.emplace_back(var);
}

}  // namespace njhseq
