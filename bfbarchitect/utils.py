import logging
import math
from bisect import bisect_left
import pandas as pd
import pysam
import re

def create_logger(name, log_file=None):
    """Create a logger"""
    if log_file is None:
        # Create a dummy logger that does nothing
        logger = logging.getLogger(name)
        logger.addHandler(logging.NullHandler())
        return logger
    
    logger = logging.getLogger(name)
    logger.setLevel(logging.DEBUG)
    
    logger.handlers.clear()
    
    # Create file handler
    handler = logging.FileHandler(log_file, mode='w')
    handler.setLevel(logging.DEBUG)
    
    # Create formatter
    formatter = logging.Formatter('[%(name)s:%(levelname)s]\t%(message)s')
    handler.setFormatter(formatter)
    
    logger.addHandler(handler)
    return logger

def get_normal_coverage(cns_fn, bam_fn, cnr_fn=None):
    cns = pd.read_csv(cns_fn, sep="\t", dtype={"chromosome": str})
    if cnr_fn is not None:
        try:
            estimate = _cnr_normal_coverage(cns, bam_fn, cnr_fn)
        except (OSError, ValueError) as exc:
            logging.getLogger('BFBArchitect').warning(
                'Could not use CNVkit bins from %s: %s. Using the .cns-only estimate.', cnr_fn, exc)
        else:
            if estimate is not None:
                return estimate
            logging.getLogger('BFBArchitect').warning(
                'Insufficient usable autosomal baseline bins in %s. Using the .cns-only estimate.', cnr_fn)

    # Keep the legacy .cns-only estimate for runs without usable bins.
    sex_chr = re.compile(r"^(chr)?[XY]$", re.IGNORECASE)
    segments = cns[~cns.chromosome.str.fullmatch(sex_chr, na=False)].sort_values('log2')
    middle = int(len(segments) / 2.4)
    left, right = middle, middle + 1
    total_bases = total_length = span = 0
    while span < 10_000_000 and (left >= 0 or right < len(segments)):
        for index in (left, right):
            if 0 <= index < len(segments):
                row = segments.iloc[index]
                start, end = int(row.start), int(row.end)
                coverage, _ = get_coverage_and_rc(bam_fn, (row.chromosome, start, end))
                length = end - start + 1
                total_bases += coverage * length
                total_length += length
                span += end - start
        left -= 1
        right += 1
    coverage = total_bases / total_length if total_length else 0
    if not math.isfinite(coverage) or coverage <= 0:
        raise ValueError('Could not estimate positive normal coverage. Provide --coverage.')
    return coverage


def _cnr_normal_coverage(cns, bam_fn, cnr_fn):
    # The ratios are CNVkit-relative. Absolute two-copy depth would require
    # independent evidence that the chosen neutral regions are diploid.
    dtypes = {'chromosome': str, 'start': int, 'end': int,
              'log2': float, 'depth': float, 'weight': float}
    bins = pd.read_csv(cnr_fn, sep="\t", usecols=list(dtypes), dtype=dtypes)
    bins = bins[(bins.weight >= 0.5) & (bins.weight < math.inf) &
                (bins.depth > 0) & (bins.depth < math.inf) &
                (bins.log2.abs() < math.inf) & (bins.start >= 0) & (bins.end > bins.start)]
    by_chrom = {}
    for chrom, frame in bins.groupby('chromosome', sort=False):
        frame = frame.sort_values('start')
        starts, ends = frame.start.tolist(), frame.end.tolist()
        if all(end <= start for end, start in zip(ends, starts[1:])):
            by_chrom[chrom] = (starts, ends)

    anchors = cns[cns.chromosome.str.fullmatch(r'(?:chr)?[0-9]+', case=False, na=False) &
                  (cns.log2.abs() <= 0.25)].copy()
    anchors['distance_to_neutral'] = anchors.log2.abs()
    anchors = anchors.sort_values('distance_to_neutral', kind='stable')

    estimates, bases_by_chrom, total_bases = [], {}, 0
    with pysam.AlignmentFile(bam_fn, 'rb') as bam:
        references = set(bam.references)
        for row in anchors.itertuples(index=False):
            chrom = row.chromosome
            used = bases_by_chrom.get(chrom, 0)
            remaining = min(10_000_000 - total_bases, 2_000_000 - used, 1_000_000)
            if remaining <= 0 or chrom not in by_chrom or chrom not in references:
                continue

            starts, ends = by_chrom[chrom]
            first = bisect_left(starts, row.start)
            last = bisect_left(starts, row.end, first)
            spans = []
            for start, end in zip(starts[first:last], ends[first:last]):
                if end > row.end:
                    break
                if spans and start == spans[-1][1]:
                    spans[-1] = (spans[-1][0], end)
                else:
                    spans.append((start, end))
            available = sum(end - start for start, end in spans)
            if not available or available < 0.9 * (row.end - row.start):
                continue

            # Sample at most 1 Mb per anchor and 2 Mb per chromosome so a
            # single interval cannot dominate. Adjacent bins use one BAM scan.
            aligned_bases = sampled_bases = 0
            for start, end in spans:
                end = min(end, start + remaining - sampled_bases)
                aligned, _ = _count_aligned_bases(bam, chrom, int(start), int(end), 0)
                aligned_bases += aligned
                sampled_bases += end - start
                if sampled_bases == remaining:
                    break
            if not aligned_bases:
                continue
            estimates.append((aligned_bases / sampled_bases / 2**row.log2, sampled_bases))
            bases_by_chrom[chrom] = used + sampled_bases
            total_bases += sampled_bases
            if total_bases == 10_000_000:
                break

    if total_bases < 1_000_000 or len(bases_by_chrom) < 2:
        return None
    cumulative = 0
    for estimate, bases in sorted(estimates):
        cumulative += bases
        if cumulative * 2 >= total_bases:
            logging.getLogger('BFBArchitect').info(
                'Estimated normal coverage using %s: %.3fx from %d eligible bases across %d autosomes.',
                cnr_fn, estimate, total_bases, len(bases_by_chrom))
            return estimate


def get_chrom_length(bam_fn, chrom):
    """Return the length of chrom from the BAM header, or None if not present."""
    with pysam.AlignmentFile(bam_fn, 'rb') as bam:
        lengths = dict(zip(bam.references, bam.lengths))
    return lengths.get(chrom)


def _count_aligned_bases(bam, chrom, start, end, qc_threshold):
    total_bases = read_count = 0
    for read in bam.fetch(chrom, start, end):
        if read.mapping_quality < qc_threshold or read.seq is None:
            continue
        read_count += 1
        for block_start, block_end in read.get_blocks():
            if block_end < start or block_start > end:
                continue
            total_bases += min(block_end, end) - max(block_start, start)
    return total_bases, read_count


def get_coverage_and_rc(bam_fn, interval, qc_threshold=0):
    chrom, start, end = interval
    with pysam.AlignmentFile(bam_fn, "rb") as bam:
        aligned_bases, read_count = _count_aligned_bases(bam, chrom, start, end, qc_threshold)
    return aligned_bases / (end - start + 1), read_count
