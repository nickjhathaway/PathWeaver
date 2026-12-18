/*
 * FragmentSizeEstimator.cpp
 *
 *  Created on: Dec 16, 2026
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

#include "FragmentSizeEstimator.hpp"

#include <njhseq/HtsUtils/BamReader.hpp>
#include <njhseq/IO/OutputStream.hpp>

#include <cmath>
#include <numeric>

namespace njhseq {

FragmentSizeEstimator::Result FragmentSizeEstimator::estimate(const bfs::path & bamFnp, const Pars & pars){
	Result ret;
	BamReader reader;
	if(!reader.Open(bamFnp.string()) || !reader.LocateIndex()){
		std::stringstream ss;
		ss << __PRETTY_FUNCTION__ << ", error, couldn't open " << bamFnp << " and its index: " << reader.GetErrorString() << "\n";
		throw std::runtime_error{ss.str()};
	}
	struct Window {
		uint32_t refId_;
		uint32_t start_;
	};
	std::vector<Window> windows;
	{
		const auto & refs = reader.GetReferenceData();
		const uint32_t needed = pars.windowSize_ + pars.maxFragmentSize_;
		uint64_t total = 0;
		for(const auto & ref : refs){
			total += ref.RefLength > needed ? ref.RefLength - needed : 0;
		}
		if(0 == total || 0 == pars.numWindows_){
			return ret;
		}
		const uint64_t step = std::max<uint64_t>(pars.windowSize_, total / pars.numWindows_);
		uint64_t next = step / 2;
		uint64_t refStart = 0; //of the references placed one after another
		for(const auto refId : iter::range<uint32_t>(refs.size())){
			const uint64_t len = refs[refId].RefLength > needed ? refs[refId].RefLength - needed : 0;
			for(; next < refStart + len; next += step){
				windows.emplace_back(Window{refId, static_cast<uint32_t>(next - refStart)});
			}
			refStart += len;
		}
	}
	if(windows.empty()){
		return ret;
	}
	//go over the genome several times with wide steps, so stopping early still covers all of it
	std::vector<uint32_t> order;
	const uint32_t passes = 10;
	for(uint32_t pass = 0; pass < passes; ++pass){
		for(uint32_t pos = pass; pos < windows.size(); pos += passes){
			order.emplace_back(pos);
		}
	}
	std::vector<uint32_t> sizes;
	for(const auto pos : order){
		const auto & window = windows[pos];
		const uint32_t windowEnd = window.start_ + pars.windowSize_;
		if(!reader.SetRegion(window.refId_, window.start_, window.refId_, windowEnd + pars.maxFragmentSize_)){
			std::stringstream ss;
			ss << __PRETTY_FUNCTION__ << ", error, couldn't read " << bamFnp << ": " << reader.GetErrorString() << "\n";
			throw std::runtime_error{ss.str()};
		}
		std::unordered_map<std::string, std::pair<uint32_t, uint32_t>> firsts; //start and size of pairs whose left mate was read
		std::unordered_set<std::string> early;
		std::vector<std::pair<uint32_t, uint32_t>> windowPairs;
		BamAlignment bAln;
		while(reader.GetNextAlignmentCore(bAln)){
			if(!bAln.IsPaired() || !bAln.IsMapped() || !bAln.IsMateMapped() || !bAln.IsPrimaryAlignment() || bAln.IsDuplicate() || bAln.IsFailedQC()
					|| bAln.MapQuality < pars.minMapQuality_ || bAln.RefID != bAln.MateRefID || bAln.IsReverseStrand() == bAln.IsMateReverseStrand()){
				continue;
			}
			if(!bAln.IsReverseStrand()){
				if(bAln.Position >= window.start_ && bAln.Position < windowEnd && bAln.InsertSize > 0 && static_cast<uint32_t>(bAln.InsertSize) <= pars.maxFragmentSize_){
					const auto found = std::make_pair(bAln.Position, static_cast<uint32_t>(bAln.InsertSize));
					if(early.erase(bAln.Name) > 0){
						windowPairs.emplace_back(found);
					} else {
						firsts[bAln.Name] = found;
					}
				}
			} else {
				auto search = firsts.find(bAln.Name);
				if(firsts.end() != search){
					windowPairs.emplace_back(search->second);
					firsts.erase(search);
				} else if(bAln.Position == bAln.MatePosition){
					//starts at the same place as its mate and was read first
					early.emplace(bAln.Name);
				}
			}
		}
		if(windowPairs.empty()){
			continue;
		}
		//by start and not by when the mate was read, which would be the short ones first
		std::sort(windowPairs.begin(), windowPairs.end());
		if(windowPairs.size() > pars.maxPairsPerWindow_){
			windowPairs.resize(pars.maxPairsPerWindow_);
		}
		++ret.windows_;
		for(const auto & p : windowPairs){
			sizes.emplace_back(p.second);
		}
		if(sizes.size() >= pars.enoughPairs_){
			break;
		}
	}
	ret.pairs_ = sizes.size();
	if(sizes.size() < pars.minPairs_ || ret.windows_ < pars.minWindows_){
		return ret;
	}
	std::sort(sizes.begin(), sizes.end());
	ret.median_ = sizes[sizes.size()/2];
	const auto trim = static_cast<uint64_t>(sizes.size() * pars.trimFrac_);
	const auto first = sizes.begin() + trim;
	const auto last = sizes.end() - trim;
	const double count = std::distance(first, last);
	ret.mean_ = std::accumulate(first, last, 0.0) / count;
	double squares = 0;
	for(auto it = first; it != last; ++it){
		squares += (*it - ret.mean_) * (*it - ret.mean_);
	}
	ret.sd_ = std::sqrt(squares / count);
	return ret;
}

void FragmentSizeEstimator::write(const OutOptions & outOpts, const std::string & sampName, const std::string & source, double mean, double sd, const Result & res){
	OutputStream out(outOpts);
	out << "sample\tsource\tmean\tsd\tmedian\tpairs\twindows" << "\n";
	out << sampName << "\t" << source << "\t" << mean << "\t" << sd << "\t" << res.median_ << "\t" << res.pairs_ << "\t" << res.windows_ << std::endl;
}

}  // namespace njhseq
