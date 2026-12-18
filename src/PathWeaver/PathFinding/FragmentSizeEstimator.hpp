#pragma once
/*
 * FragmentSizeEstimator.hpp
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

#include <njhseq/IO/IOOptions/OutOptions.hpp>

namespace njhseq {

/**@brief The fragment sizes of a library, from read pairs in windows spread evenly over the genome
 *
 * Pairs count when both mates map uniquely and face each other, which leaves out repetitive regions. A window has all the pairs
 * that start in it however far their mates are, so long fragments aren't missed like they are in the reads of one short region.
 */
class FragmentSizeEstimator {
public:
	struct Pars {
		uint32_t numWindows_ = 500;
		uint32_t windowSize_ = 2000;
		uint32_t minMapQuality_ = 30; //!< of both mates
		uint32_t maxFragmentSize_ = 3000;
		uint32_t maxPairsPerWindow_ = 200; //!< so regions with a lot of reads don't decide the sizes
		uint32_t enoughPairs_ = 20000; //!< stop after this many
		uint32_t minPairs_ = 500; //!< not estimated with fewer
		uint32_t minWindows_ = 50; //!< not estimated with pairs in fewer windows, like with amplicons
		double trimFrac_ = 0.005; //!< fraction of the pairs left out at each end of the sizes
	};
	struct Result {
		uint64_t pairs_ = 0;
		uint32_t windows_ = 0; //!< with pairs
		double mean_ = 0; //!< 0 when there weren't enough pairs
		double sd_ = 0;
		double median_ = 0;
		bool estimated() const { return mean_ > 0 && sd_ > 0; }
	};

	/**@brief Estimate the sizes, needs a bam with an index
	 * @throws if the bam can't be read
	 */
	static Result estimate(const bfs::path & bamFnp, const Pars & pars);

	/**@brief Write the sizes used and where they are from
	 */
	static void write(const OutOptions & outOpts, const std::string & sampName, const std::string & source, double mean, double sd, const Result & res);
};

}  // namespace njhseq
