"""Read-supported linear paths in final BFB segment coordinates."""
from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import dataclass
import logging
import re

LOGGER = logging.getLogger('BFBArchitect')


@dataclass(frozen=True)
class ReadPath:
    """Signed, one-based segment occurrences and number of supporting reads."""
    segments: tuple[int, ...]
    support: int = 1


def reverse_path(path):
    return tuple(-x for x in reversed(path))


def normalize_read_paths(read_paths, segment_count=None):
    counts = Counter()
    for path in read_paths or ():
        tokens = tuple(path.segments)
        if not tokens or any(type(x) is not int or x == 0 for x in tokens):
            raise ValueError('Read paths require nonzero signed integer segment IDs')
        if segment_count is not None and any(abs(x) > segment_count for x in tokens):
            raise ValueError('Read path segment ID exceeds the final segment count')
        if type(path.support) is not int or path.support <= 0:
            raise ValueError('Read path support must be a positive integer')
        counts[min(tokens, reverse_path(tokens))] += path.support
    return [ReadPath(tokens, count) for tokens, count in sorted(counts.items())]


def path_is_satisfied(sequence, path):
    """Exact contiguous match in either orientation; never wrap a linear path."""
    sequence, path = tuple(sequence), tuple(path)
    patterns = {path, reverse_path(path)}
    return bool(path) and any(sequence[i:i+len(path)] in patterns
                              for i in range(len(sequence)-len(path)+1))


def read_path_metrics(sequence, read_paths):
    paths = normalize_read_paths(read_paths)
    satisfied = [i for i, p in enumerate(paths, 1) if path_is_satisfied(sequence, p.segments)]
    return dict(satisfied=satisfied, constraints=len(paths),
                support_satisfied=sum(paths[i-1].support for i in satisfied),
                support_total=sum(p.support for p in paths))


def _automaton(path):
    """Prefix matcher with an absorbing 'seen' state for path or its reverse."""
    patterns = {tuple(path), reverse_path(path)}
    prefixes = sorted({p[:i] for p in patterns for i in range(len(p))}, key=lambda p: (len(p), p))
    index = {p: i for i, p in enumerate(prefixes)}
    accepted = len(prefixes)
    transitions = {}

    def advance(state, block):
        for symbol in block:
            if state == accepted:
                break
            key = (state, symbol)
            if key not in transitions:
                text = prefixes[state] + (symbol,)
                if any(text[-len(p):] == p for p in patterns):
                    destination = accepted
                else:
                    suffix = max((p for p in prefixes if not p or text[-len(p):] == p), key=len)
                    destination = index[suffix]
                transitions[key] = destination
            state = transitions[key]
        return state

    return accepted + 1, accepted, advance


def add_read_path_model(cs, read_paths, initial_sequence, binary, constrain):
    """Encode exact matching over consecutive-sequence blocks for each solver.

    Exactly one cs and prefix state are active at each time. Their joint
    transition forces the next state. A path contributes its weight once only.
    The adapters create binary variables and linear equalities/inequalities.
    """
    blocks, times = {}, set()
    for key in cs:
        i, j, direction, t = map(int, key.split('_'))
        prefix = f'{i}_{j}_{direction}'
        blocks[prefix] = tuple(range(i, j+1)) if direction == 0 else tuple(-x for x in range(j, i-1, -1))
        times.add(t)
    weighted = []
    for pi, path in enumerate(read_paths):
        if path_is_satisfied(initial_sequence, path.segments):
            continue  # Constant across all primary-optimal solutions.
        count, accepted, advance = _automaton(path.segments)
        states = {(t, q): binary(f'rp_{pi}_{t}_{q}')
                  for t in range(max(times)+1) for q in range(count)}
        for t in range(max(times)+1):
            constrain([(1, states[t, q]) for q in range(count)], 'eq', 1, f'rp_one_{pi}_{t}')
        constrain([(1, states[0, 0])], 'eq', 1, f'rp_initial_{pi}')
        for q in range(count):
            groups = defaultdict(list)
            for prefix, block in blocks.items():
                groups[advance(q, block)].append(prefix)
            for t in sorted(times):
                for destination, prefixes in groups.items():
                    terms = [(1, states[t, destination]), (-1, states[t-1, q])]
                    terms += [(-1, cs[f'{prefix}_{t}']) for prefix in prefixes]
                    constrain(terms, 'ge', -1, f'rp_step_{pi}_{t}_{q}_{destination}')
        weighted.append((path.support, states[max(times), accepted]))
    return weighted


@dataclass(frozen=True)
class _Alignment:
    chrom: str
    start: int
    end: int
    strand: str
    cigar: str
    mapq: int
    query_start: int
    query_end: int


def _alignment(chrom, start, strand, cigar, mapq):
    if __package__:
        from bfbarchitect.SVCaller import query_ends_from_cigar
    else:
        from SVCaller import query_ends_from_cigar
    operations = re.findall(r'(\d+)([MIDNSHP=X])', cigar)
    if strand not in ('+', '-') or ''.join(n+op for n, op in operations) != cigar or not operations or any(int(n) <= 0 for n, _ in operations):
        raise ValueError('Invalid alignment CIGAR or strand')
    qstart, qend, length = query_ends_from_cigar(cigar, strand)
    if start < 0 or length <= 0 or qend <= qstart:
        raise ValueError('Empty alignment')
    return _Alignment(chrom, start, start+length, strand, cigar, mapq, qstart, qend)


def _project_alignment(alignment, segments):
    """Project matched bases only; unmodeled matches form a chain barrier."""
    overlaps = Counter()
    position = alignment.start
    intervals = segments.get(alignment.chrom, ())  # Sorted, disjoint intervals.
    segment_index = 0
    for length, operation in re.findall(r'(\d+)([MIDNSHP=X])', alignment.cigar):
        length = int(length)
        if operation in 'M=X':
            # Reference positions advance monotonically through the CIGAR.
            # Avoid scanning every segment for each short match operation.
            while segment_index < len(intervals) and intervals[segment_index][1] <= position:
                segment_index += 1
            cursor = segment_index
            covered = 0
            while cursor < len(intervals) and intervals[cursor][0] < position+length:
                start, end, index = intervals[cursor]
                overlap = max(0, min(position+length, end)-max(position, start))
                overlaps[index] += overlap
                covered += overlap
                cursor += 1
            if covered != length:
                return None
        if operation in 'MDN=X':
            position += length
    order = [index for _, _, index in segments.get(alignment.chrom, ()) if overlaps[index]]
    if alignment.strand == '-':
        order.reverse()
    return [(index if alignment.strand == '+' else -index, overlaps[index]) for index in order] or None


def read_paths_from_bam(bam_file, segments, min_mapq=20, min_overlap=500, max_query_gap=100):
    """Extract paths spanning >=3 segment occurrences in query order.

    Native BFB segment endpoints are inclusive. BAM and SA reference starts
    are converted to zero-based half-open intervals. Only matched CIGAR bases
    anchor segment visits; weak alignment-end segment overhangs are trimmed.
    Low-quality, off-model and discontinuous alignments
    split the chain, so filtering cannot invent adjacency across a gap.
    """
    import pysam
    if min_overlap <= 0 or max_query_gap < 0:
        raise ValueError('Invalid read path anchor or query-gap threshold')
    counts = Counter()
    malformed = set()
    with pysam.AlignmentFile(bam_file, 'rb') as bam:
        references = set(bam.references)

        def chrom_name(chrom):
            if chrom in references:
                return chrom
            matches = [r for r in references if (r[3:] if r.startswith('chr') else r) == (chrom[3:] if chrom.startswith('chr') else chrom)]
            if len(matches) != 1:
                raise ValueError(f'Cannot uniquely map segment chromosome {chrom!r} to BAM references')
            return matches[0]

        modeled = defaultdict(list)
        for index, segment in enumerate(segments, 1):
            chrom, start, end = segment[:3]
            if start < 0 or end < start:
                raise ValueError('Invalid BFB segment coordinates')
            modeled[chrom_name(chrom)].append((start, end+1, index))
        grouped = defaultdict(dict)
        for chrom, intervals in modeled.items():
            intervals.sort()
            merged = []
            for start, end, _ in intervals:
                if merged and start < merged[-1][1]:
                    raise ValueError('BFB segments must not overlap')
                if merged and start == merged[-1][1]:
                    merged[-1] = (merged[-1][0], end)
                else:
                    merged.append((start, end))
            for start, end in merged:
                for read in bam.fetch(chrom, start, end):
                    if read.is_unmapped or read.is_secondary or read.is_qcfail:
                        continue
                    name = read.query_name
                    if name is None:
                        continue  # Unnamed records cannot provide deduplicated support.
                    raw = [(read.reference_name, read.reference_start, '-' if read.is_reverse else '+', read.cigarstring, read.mapping_quality)]
                    try:
                        if read.has_tag('SA'):
                            for entry in read.get_tag('SA').strip(';').split(';'):
                                if not entry:
                                    continue
                                ref, pos, strand, cigar, mapq, nm = entry.split(',')
                                raw.append((ref, int(pos)-1, strand, cigar, int(mapq)))
                        for raw_index, fields in enumerate(raw):
                            alignment = _alignment(*fields)
                            # SA tags may simplify internal gaps and clipping for
                            # the same mapping. Deduplicate by reference/query
                            # spans, preferring the actual BAM record's CIGAR.
                            key = (alignment.chrom, alignment.start, alignment.end,
                                   alignment.strand, alignment.query_start, alignment.query_end)
                            is_record = raw_index == 0
                            previous = grouped[name].get(key)
                            if previous is None or (is_record, alignment.mapq) > (previous[1], previous[0].mapq):
                                grouped[name][key] = (alignment, is_record)
                    except (ValueError, TypeError):
                        malformed.add(name)
        for name, alignments in grouped.items():
            if name in malformed:
                continue
            block, observed = [], set()
            previous = None

            def finish():
                path = tuple(token for token, _ in block)
                if len(path) >= 3:
                    observed.add(min(path, reverse_path(path)))
                block.clear()

            for alignment in sorted((entry[0] for entry in alignments.values()), key=lambda a: (a.query_start, a.query_end, a.chrom, a.start)):
                projected = _project_alignment(alignment, modeled) if alignment.mapq >= min_mapq else None
                if projected:
                    # Small breakpoint overhangs must not become extra visits.
                    # Anchor each alignment endpoint before joining its path.
                    while projected and projected[0][1] < min_overlap:
                        projected.pop(0)
                    while projected and projected[-1][1] < min_overlap:
                        projected.pop()
                if not projected:
                    finish()
                    previous = None
                    continue
                gap = alignment.query_start - previous.query_end if previous else 0
                if previous and abs(gap) > max_query_gap:
                    finish()
                # Join split mappings of one visit, but retain true revisits.
                reference_gap = (alignment.start-previous.end if alignment.strand == '+' else previous.start-alignment.end) if previous else None
                if block and previous and abs(gap) <= max_query_gap and alignment.chrom == previous.chrom and alignment.strand == previous.strand and abs(reference_gap) <= max_query_gap and block[-1][0] == projected[0][0]:
                    block[-1] = (block[-1][0], block[-1][1]+projected[0][1])
                    projected = projected[1:]
                block.extend(projected)
                previous = alignment
            finish()
            counts.update(observed)
    paths = [ReadPath(path, support) for path, support in sorted(counts.items())]
    LOGGER.info('Read paths: %d distinct constraints, %d path-support observations; %d malformed reads skipped.', len(paths), sum(counts.values()), len(malformed))
    return paths
