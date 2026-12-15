#pragma once
/*
 * CircularContigTrimmer.hpp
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

#include <njhseq/GenomeUtils.h>

namespace njhseq {

/**@brief Trims contigs of a circular genome (mitochondrion, apicoplast, plasmid) to the start and end of its linear reference
 *
 * A contig that goes all the way around a circle ends in the same sequence it starts with, as the assembly graph's last
 * node leads back to its first. Only such a contig is cut open at the reference's start: the repeated end is dropped and
 * the contig rotated, so every output base and every junction comes from the contig.
 *
 * A contig whose ends don't repeat isn't joined, however close its ends are in the reference: what lies between them is
 * unknown (often a variant the graph branches at). It's trimmed only if it spans the reference start to end as it is.
 *
 * The reference's start and end are found with exact k-mer matches, so there's no alignment of the whole genome.
 */
class CircularContigTrimmer {
public:
	struct TrimPars {
		uint32_t minEndOverlap_ = 20; /**< shortest repeated end that closes a circle, normally the k-mer length - 1 */
		uint32_t anchorLen_ = 25; /**< length of the exact matches that place the reference's start and end */
		uint32_t maxAnchorOffset_ = 150; /**< how far in from the reference's start and end to look for them */
	};

	enum class TrimResult {
		CLOSED, /**< the ends repeat and the circle passes the reference's start, output is the whole circle */
		SPANS, /**< not closed but has the reference's start through end in one piece, trimmed to that */
		NOTSPANNING /**< the contig is returned as it is (in the reference's direction) */
	};

	/**@brief The length of the longest end of seq that is also its start, shorter than seq itself
	 *
	 */
	static uint32_t endOverlapLen(const std::string & seq);

	/**@brief Trim to the reference, see class description
	 *
	 * @param seq the contig, changed in place; on_ is set to whether it spans the reference
	 */
	static TrimResult trimToRef(seqInfo & seq, const seqInfo & ref, const TrimPars & pars);
};

}  // namespace njhseq
