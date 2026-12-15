/*
 * CircularContigTrimmer.cpp
 *
 *  Created on: Dec 14, 2026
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

#include "CircularContigTrimmer.hpp"

namespace njhseq {

namespace {

bool occursOnce(const std::string & seq, const std::string & kmer){
	const auto first = seq.find(kmer);
	return std::string::npos != first && std::string::npos == seq.find(kmer, first + 1);
}

uint32_t countSharedKmers(const std::unordered_set<std::string> & refKmers, const std::string & seq, uint32_t klen){
	uint32_t ret = 0;
	for(size_t pos = 0; pos + klen <= seq.size(); ++pos){
		if(refKmers.count(seq.substr(pos, klen)) > 0){
			++ret;
		}
	}
	return ret;
}

}  // namespace

uint32_t CircularContigTrimmer::endOverlapLen(const std::string & seq){
	if(seq.size() < 2){
		return 0;
	}
	//borders[i] is the length of the longest start of seq that also ends at i (and isn't all of it)
	std::vector<uint32_t> borders(seq.size(), 0);
	for(size_t pos = 1; pos < seq.size(); ++pos){
		uint32_t length = borders[pos - 1];
		while(length > 0 && seq[pos] != seq[length]){
			length = borders[length - 1];
		}
		borders[pos] = seq[pos] == seq[length] ? length + 1 : 0;
	}
	return borders.back();
}

CircularContigTrimmer::TrimResult CircularContigTrimmer::trimToRef(seqInfo & seq, const seqInfo & ref, const TrimPars & pars){
	seq.on_ = false;
	const uint32_t klen = pars.anchorLen_;
	const std::string refSeq = njh::strToUpperRet(ref.seq_);
	if(refSeq.size() < klen || seq.seq_.size() < klen){
		return TrimResult::NOTSPANNING;
	}
	{
		std::unordered_set<std::string> refKmers;
		for(size_t pos = 0; pos + klen <= refSeq.size(); ++pos){
			refKmers.emplace(refSeq.substr(pos, klen));
		}
		auto revComp = seq;
		revComp.reverseComplementRead(false, true);
		if(countSharedKmers(refKmers, njh::strToUpperRet(revComp.seq_), klen) >
			 countSharedKmers(refKmers, njh::strToUpperRet(seq.seq_), klen)){
			seq = revComp;
		}
	}
	const std::string contig = njh::strToUpperRet(seq.seq_);
	const uint32_t lastOffset = std::min<uint32_t>(pars.maxAnchorOffset_, refSeq.size() - klen);

	const uint32_t overlap = endOverlapLen(contig);
	if(overlap >= pars.minEndOverlap_){
		const int64_t circleLen = static_cast<int64_t>(contig.size()) - overlap;
		//the circle plus enough of its start again to find matches that cross where the contig was open
		std::string circle = contig.substr(0, circleLen);
		for(uint32_t pos = 0; pos + 1 < klen; ++pos){
			circle.push_back(circle[pos]);
		}
		int64_t start = -1;
		int64_t end = -1;
		for(uint32_t offset = 0; offset <= lastOffset && (start < 0 || end < 0); ++offset){
			const auto fromStart = refSeq.substr(offset, klen);
			if(start < 0 && occursOnce(refSeq, fromStart) && occursOnce(circle, fromStart)){
				start = ((static_cast<int64_t>(circle.find(fromStart)) - offset) % circleLen + circleLen) % circleLen;
			}
			const auto fromEnd = refSeq.substr(refSeq.size() - klen - offset, klen);
			if(end < 0 && occursOnce(refSeq, fromEnd) && occursOnce(circle, fromEnd)){
				end = (static_cast<int64_t>(circle.find(fromEnd)) + klen + offset) % circleLen;
			}
		}
		if(start >= 0 && end >= 0){
			//the reference's end has to lead into its start, a loop that has only part of the genome doesn't do that
			const int64_t apart = start > end ? start - end : end - start;
			if(std::min<int64_t>(apart, circleLen - apart) <= pars.maxAnchorOffset_){
				auto rotated = seq.getSubRead(start, circleLen - start);
				if(start > 0){
					rotated.append(seq.getSubRead(0, start));
				}
				seq = rotated;
				seq.on_ = true;
				return TrimResult::CLOSED;
			}
		}
	}

	//not a closed circle, look for the reference's start through end in one piece
	int64_t start = -1;
	for(uint32_t offset = 0; offset <= lastOffset && start < 0; ++offset){
		const auto fromStart = refSeq.substr(offset, klen);
		if(occursOnce(refSeq, fromStart)){
			const auto pos = contig.find(fromStart);
			if(std::string::npos != pos && pos >= offset){
				start = static_cast<int64_t>(pos) - offset;
			}
		}
	}
	if(start >= 0){
		for(uint32_t offset = 0; offset <= lastOffset; ++offset){
			const auto fromEnd = refSeq.substr(refSeq.size() - klen - offset, klen);
			if(occursOnce(refSeq, fromEnd)){
				const auto pos = contig.find(fromEnd, start);
				if(std::string::npos != pos && pos + klen + offset <= contig.size()){
					seq = seq.getSubRead(start, pos + klen + offset - start);
					seq.on_ = true;
					return TrimResult::SPANS;
				}
			}
		}
	}
	return TrimResult::NOTSPANNING;
}

}  // namespace njhseq
