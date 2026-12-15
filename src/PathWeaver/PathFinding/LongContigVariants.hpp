#pragma once
/*
 * LongContigVariants.hpp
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

#include <njhseq/objects/seqContainers/refVariants.hpp>
#include <njhseq/alignment/aligner.h>

namespace njhseq {

/**@brief The base differences between two long contigs, without aligning them to each other in full
 *
 * An alignment's table grows with the square of the length, 16 bytes a cell is 19 GB for two 34 kb contigs. Here exact
 * matches found once in both contigs are put in order and only the stretches between them are aligned, so it takes
 * memory for the longest stretch. Stretches that are too long to come from the same sequence are left out, as are the
 * parts of a contig that go on past the other one.
 */
class LongContigVariants {
public:
	struct Pars {
		uint32_t anchorLen_ = 31; /**< length of the exact matches */
		uint32_t maxStretch_ = 1000; /**< longest stretch between matches that's aligned */
	};

	/**@brief Add the mismatches of other to ref, like refVariants::addVariant() but with mismatches only
	 *
	 * @param alignerObj used for the stretches between the matches, needs end gaps scored like internal gaps
	 */
	static void addMismatches(refVariants & ref, const seqInfo & other, aligner & alignerObj, const Pars & pars);
};

}  // namespace njhseq
