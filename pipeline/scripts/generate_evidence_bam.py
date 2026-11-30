#!/usr/bin/env python

__author__ = "Sarath Kumar Murugan"
__copyright__ = "Copyright 2024, Sarath Murugan"
__email__ = "sarath.murugan@outlook.com"

"""
Generate an evidence bam for GRIDSS structural variants and (optionally)
flag variants whose read support is dominated by PCR duplicates.

PCR duplicates that survive MarkDuplicates are common at SV breakpoints:
for chimeric (split) reads bwa may pick a different segment as the primary
alignment for each copy, so Picard computes different duplicate keys and
keeps all copies. Here every supporting fragment is keyed on the unclipped
5' position of each mate, taken from whichever alignment segment (primary
or supplementary) covers the first base of the read, which is independent
of the primary/supplementary choice. Fragments whose keys agree within
--tolerance bp are collapsed into one unique molecule.
"""

import os
import argparse
import bisect
import shutil
import logging
import tempfile
from collections import Counter, defaultdict

import pysam

FILTER_ID = "SAME_START_READS"
CLIP_OPS = (4, 5)  # BAM_CSOFT_CLIP, BAM_CHARD_CLIP


def leading_clip(aln):
    """Number of clipped bases before the first aligned base, in read orientation."""
    op, length = aln.cigartuples[-1] if aln.is_reverse else aln.cigartuples[0]
    return length if op in CLIP_OPS else 0


def unclipped_five_prime(aln):
    """(chrom, strand, position) of the unclipped 5' end of an alignment."""
    if aln.is_reverse:
        op, length = aln.cigartuples[-1]
        pos = aln.reference_end + (length if op in CLIP_OPS else 0)
        return (aln.reference_name, "-", pos)
    op, length = aln.cigartuples[0]
    pos = aln.reference_start - (length if op in CLIP_OPS else 0)
    return (aln.reference_name, "+", pos)


def fragment_key(alignments):
    """
    Duplicate key for one read name: the sorted 5' anchors of each mate.
    Returns None if the fragment has no usable alignment.
    """
    segments = defaultdict(list)
    for aln in alignments:
        if aln.is_unmapped or aln.is_secondary or not aln.cigartuples:
            continue
        segments[aln.is_read2].append(aln)

    anchors = []
    for alns in segments.values():
        # The segment with the smallest leading clip holds the read's 5' end,
        # regardless of whether bwa flagged it primary or supplementary.
        anchor = min(alns, key=lambda a: (leading_clip(a), a.is_supplementary))
        anchors.append(unclipped_five_prime(anchor))

    return tuple(sorted(anchors)) if anchors else None


class UnionFind:
    def __init__(self, n):
        self.parent = list(range(n))

    def find(self, i):
        while self.parent[i] != i:
            self.parent[i] = self.parent[self.parent[i]]
            i = self.parent[i]
        return i

    def union(self, i, j):
        ri, rj = self.find(i), self.find(j)
        if ri != rj:
            self.parent[max(ri, rj)] = min(ri, rj)


def keys_match(a, b, tolerance):
    """
    Two fragment keys are duplicates if they have the same number of anchors
    and every anchor matches (same chrom/strand, within tolerance). Keys with
    a single anchor (mate absent from the bam) are not matched against paired
    keys, as they could otherwise chain distinct molecules together.
    """
    if len(a) != len(b):
        return False
    return all(ca == cb and sa == sb and abs(pa - pb) <= tolerance
               for (ca, sa, pa), (cb, sb, pb) in zip(a, b))


def cluster_fragments(keys, tolerance):
    """
    Collapse read names into unique molecules.
    :param keys: dict read_name -> fragment key
    :return: dict read_name -> cluster representative read name
    """
    names = sorted(keys)
    uf = UnionFind(len(names))

    # index anchors by (chrom, strand) for windowed candidate lookup
    index = defaultdict(list)
    for i, name in enumerate(names):
        for chrom, strand, pos in keys[name]:
            index[(chrom, strand)].append((pos, i))
    for anchors in index.values():
        anchors.sort()

    for i, name in enumerate(names):
        for chrom, strand, pos in keys[name]:
            anchors = index[(chrom, strand)]
            lo = bisect.bisect_left(anchors, (pos - tolerance, -1))
            hi = bisect.bisect_right(anchors, (pos + tolerance, len(names)))
            for _, j in anchors[lo:hi]:
                if j > i and keys_match(keys[name], keys[names[j]], tolerance):
                    uf.union(i, j)

    return {name: names[uf.find(i)] for i, name in enumerate(names)}


def build_fragment_keys(name_indexed, read_names):
    keys = {}
    for name in read_names:
        try:
            key = fragment_key(name_indexed.find(name))
        except KeyError:
            logging.debug(f"Read not found in bam: {name}")
            continue
        if key:
            keys[name] = key
    return keys


def supporting_reads(record):
    try:
        return set(record.info['BPNAMES'])
    except KeyError:
        return set()


def read_vcf_names(vcf):
    read_names = set()
    with pysam.VariantFile(vcf) as vcffile:
        for record in vcffile.fetch():
            read_names.update(supporting_reads(record))
    return read_names


def apply_filters(vcf, clusters, min_unique, max_cluster_frac, dominance_max_unique):
    """
    Annotate each variant with UNIQFRAG / DUPFRAC and add the
    SAME_START_READS filter when support is dominated by duplicates.
    The vcf is rewritten in place.
    """
    vcffile = pysam.VariantFile(vcf)
    header = vcffile.header
    if FILTER_ID not in header.filters:
        header.filters.add(FILTER_ID, None, None,
                           f"Fewer than {min_unique} unique fragments, or fewer than "
                           f"{dominance_max_unique} unique fragments with a single fragment "
                           f"accounting for >= {max_cluster_frac} of supporting reads "
                           "(likely PCR duplicates)")
    if 'UNIQFRAG' not in header.info:
        header.info.add('UNIQFRAG', 1, 'Integer',
                        "Unique fragments supporting the breakpoint after "
                        "collapsing reads with matching 5' positions")
    if 'DUPFRAC' not in header.info:
        header.info.add('DUPFRAC', 1, 'Float',
                        "Fraction of breakpoint supporting reads that are duplicates")

    fd, tmppath = tempfile.mkstemp(suffix=".vcf", dir=os.path.dirname(os.path.abspath(vcf)))
    os.close(fd)

    n_filtered = 0
    with pysam.VariantFile(tmppath, "w", header=header) as tmpvcf:
        for record in vcffile.fetch():
            reps = Counter(clusters[n] for n in supporting_reads(record) if n in clusters)
            n_reads = sum(reps.values())
            n_unique = len(reps)
            largest = max(reps.values()) if reps else 0

            record.info['UNIQFRAG'] = n_unique
            record.info['DUPFRAC'] = round(1 - n_unique / n_reads, 4) if n_reads else 0.0

            # re-evaluate from scratch: drop a flag left by a previous run
            if FILTER_ID in record.filter:
                del record.filter[FILTER_ID]
                if len(record.filter) == 0:
                    record.filter.add("PASS")

            # a dominant PCR family only matters when there are few other
            # molecules; well-supported calls are not penalised for it
            dominated = n_unique < dominance_max_unique \
                and largest >= max_cluster_frac * n_reads
            if n_unique < min_unique or dominated:
                record.filter.add(FILTER_ID)
                n_filtered += 1

            tmpvcf.write(record)

    vcffile.close()
    shutil.move(tmppath, vcf)
    logging.info(f"{n_filtered} variants flagged {FILTER_ID}")


def write_evidence_bam(samfile, name_indexed, clusters, output):
    """
    Write supporting reads; reads that are not the representative of their
    duplicate cluster get the duplicate flag (hidden by IGV by default).
    """
    unsorted = output + ".unsorted.bam"
    n_dups = 0
    with pysam.AlignmentFile(unsorted, "wb", template=samfile) as outfile:
        for name, rep in clusters.items():
            is_dup = name != rep
            n_dups += is_dup
            for aln in name_indexed.find(name):
                if aln.is_supplementary or aln.is_secondary:
                    continue
                aln.is_duplicate = is_dup
                outfile.write(aln)

    pysam.sort("-o", output, unsorted)
    os.remove(unsorted)
    pysam.index(output)
    logging.info(f"{len(clusters)} fragments written, {n_dups} flagged as duplicates")


def setup_logging(loglevel="INFO"):
    numeric_level = getattr(logging, loglevel.upper(), None)
    if not isinstance(numeric_level, int):
        raise ValueError('Invalid log level: %s' % loglevel)
    logging.basicConfig(level=numeric_level,
            format='%(levelname)s %(asctime)s %(funcName)s - %(message)s')


def main():
    parser = argparse.ArgumentParser(description=
        'Generate evidence bam for structural variants ')
    parser.add_argument('--bam', required=True, help="Input bam file ")
    parser.add_argument('--vcf', required=True, help="structural variants vcf as input")
    parser.add_argument('--readnames', help="export only readnames into txt file")
    parser.add_argument('--filter-vcf', action='store_true',
                        help=f"Apply {FILTER_ID} filter on input vcf file (in place)")
    parser.add_argument('--output', help="evidence bam for gridss variants")
    parser.add_argument('--tolerance', type=int, default=2,
                        help="bp tolerance when matching fragment 5' positions (default: 2)")
    parser.add_argument('--min-unique-fragments', type=int, default=3,
                        help="minimum unique fragments to pass the filter (default: 3)")
    parser.add_argument('--max-cluster-frac', type=float, default=0.6,
                        help="filter if one fragment cluster has >= this fraction "
                             "of supporting reads (default: 0.6)")
    parser.add_argument('--dominance-max-unique', type=int, default=5,
                        help="apply --max-cluster-frac only to variants with fewer "
                             "than this many unique fragments (default: 5)")
    args = parser.parse_args()

    setup_logging()

    logging.info(f"Extracting supporting read names from {args.vcf}")
    read_names = read_vcf_names(args.vcf)

    if args.readnames:
        with open(args.readnames, 'w') as rn_out:
            rn_out.write("\n".join(sorted(read_names)))
        logging.info(f"Exported read names into {args.readnames}")
        return

    logging.info(f"Indexing {args.bam} by read name")
    samfile = pysam.AlignmentFile(args.bam, "rb")
    name_indexed = pysam.IndexedReads(samfile)
    name_indexed.build()

    keys = build_fragment_keys(name_indexed, read_names)
    clusters = cluster_fragments(keys, args.tolerance)
    logging.info(f"{len(keys)} supporting reads collapse into "
                 f"{len(set(clusters.values()))} unique fragments")

    if args.filter_vcf:
        apply_filters(args.vcf, clusters, args.min_unique_fragments,
                      args.max_cluster_frac, args.dominance_max_unique)

    if args.output:
        write_evidence_bam(samfile, name_indexed, clusters, args.output)

    samfile.close()


if __name__ == "__main__":
    main()
