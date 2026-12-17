import argparse
import logging
import math
import os
import time
import pandas as pd

from collections import defaultdict
from pathlib import Path

if __package__:
    from bfbarchitect.read_paths import ReadPath, normalize_read_paths, read_paths_from_bam, read_path_metrics
    from bfbarchitect._version import __version__
    from bfbarchitect.SVCaller import call_SVs
    from bfbarchitect.BFBSolver import check_BFB_string, print_BFB_string
    from bfbarchitect.datatypes import CHR_CENTRO, build_centromere_dict
    from bfbarchitect.endpoint import DEFAULT_MAX_TIME, endpoint_timesteps, reconstruct_endpoint
    from bfbarchitect.utils import create_logger, get_normal_coverage, get_coverage_and_rc, get_chrom_length
else:  # run directly as a script from a source checkout
    from read_paths import ReadPath, normalize_read_paths, read_paths_from_bam, read_path_metrics
    from _version import __version__
    from SVCaller import call_SVs
    from BFBSolver import check_BFB_string, print_BFB_string
    from datatypes import CHR_CENTRO, build_centromere_dict
    from endpoint import DEFAULT_MAX_TIME, endpoint_timesteps, reconstruct_endpoint
    from utils import create_logger, get_normal_coverage, get_coverage_and_rc, get_chrom_length

BFB_OUTPUT_HEADER = f"#BFBArchitect {__version__}\n"
_DEFAULT_LP_BOUND = object()
_SEARCH_LP_BOUND = 25  # what _DEFAULT_LP_BOUND means with --multiple or read paths
_GUROBI_MISSING_IMPORT = "gurobipy is not installed"
_GUROBI_UNAVAILABLE_ERROR_CODES = {
    10009,  # NO_LICENSE
    10022,  # NETWORK
    10023,  # JOB_REJECTED
    10028,  # CLOUD
    10030,  # CSWORKER
    10032,  # SECURITY
}
_GUROBI_UNAVAILABLE_TERMS = (
    "expired",
    "failed to connect",
    "gurobipy is not installed",
    "gurobi token",
    "licence",
    "license",
    "network is unreachable",
    "no module named 'gurobipy'",
    "token server",
    "token.gurobi.com",
    "could not resolve host",
    "wls",
)
_MOSEK_LICENSE_ERROR_CODES = set(range(1000, 1029))
_MOSEK_UNAVAILABLE_TERMS = (
    "cannot connect to the license server",
    "flexlm",
    "libmosek",
    "licence",
    "license",
    "mosek is not installed",
    "no module named 'mosek'",
    "token server",
)


def _write_bfb_output_header(handle):
    handle.write(BFB_OUTPUT_HEADER)


def _lookup_chrom(d, chrom, label):
    """Dict lookup with an informative error when the chromosome is missing.

    GRCh37/hg19 data uses bare chromosome names (e.g. '7') while the
    built-in reference tables use 'chr'-prefixed names (e.g. 'chr7').
    If a lookup fails, direct the user to supply a matching BED file.
    """
    try:
        return d[chrom]
    except KeyError:
        raise KeyError(
            f"Chromosome '{chrom}' not found in {label}. "
            "If using GRCh37/hg19 chromosome naming (without the 'chr' prefix), "
            "supply a matching centromere BED file via --centromere."
        ) from None

def expand_amplicon_region(bam_fn, normal_cov, region, CN_threshold=1, size=100000, centromere_dict=None):
    if centromere_dict is None:
        centromere_dict = CHR_CENTRO
    chrom, start, end = region
    centro = _lookup_chrom(centromere_dict, chrom, 'centromere data')
    if end <= centro:
        left_bound, right_bound = 0, centro
    else:
        chr_size = get_chrom_length(bam_fn, chrom)
        if chr_size is None:
            raise KeyError(
                f"Chromosome '{chrom}' not found in BAM header. "
                "Check that --region uses the same chromosome naming as the BAM file."
            )
        left_bound, right_bound = centro, chr_size
    left = start
    while left-size >= left_bound and start - left < 100*size:
        coverage, _ = get_coverage_and_rc(bam_fn, (chrom, left-size, left))
        if round(coverage * 2 / normal_cov - 1) <= CN_threshold:
            break
        left -= size
    right = end
    while right+size <= right_bound and right - end < 100*size:
        coverage, _ = get_coverage_and_rc(bam_fn, (chrom, right, right+size))
        if round(coverage * 2 / normal_cov - 1) <= CN_threshold:
            break
        right += size
    return (chrom, left, right)

def segment_region(cns_fn, bam_fn, region, SVs, normal_cov, min_cn=4, 
                   bkp_distance=50000, CNV_segmentation=False, centromere_dict=None):
    if centromere_dict is None:
        centromere_dict = CHR_CENTRO
    # Get SV breakpoints in the BFB region and extra regions
    SV_breakpoints = defaultdict(list)
    for sv, count in SVs.items():
        flag1, flag2 = sv.is_in_region(region)
        if sv.type == 'FBI':
            if sv.strand1 == '-':
                if flag1:
                    SV_breakpoints[sv.chrom1].append(-sv.bp1)
                else:
                    SV_breakpoints[sv.chrom1+'_extra'].append(-sv.bp1)
            else:
                if flag2:
                    SV_breakpoints[sv.chrom2].append(sv.bp2)
                else:
                    SV_breakpoints[sv.chrom2+'_extra'].append(sv.bp2)
        elif flag1 == False:
            SV_breakpoints[sv.chrom1+'_extra'].append(sv.bp1 if sv.strand1 == '+' else -sv.bp1)
        elif flag2 == False:
            SV_breakpoints[sv.chrom2+'_extra'].append(sv.bp2 if sv.strand2 == '+' else -sv.bp2)
    for chrom, bkps in SV_breakpoints.items():
        SV_breakpoints[chrom] = list(set(bkps))
    # Build extra regions
    extra_regions = []
    for key in SV_breakpoints.keys():
        if key.endswith('_extra'):
            chrom = key[:-6]
            bkps = sorted([abs(bkp) for bkp in SV_breakpoints[key]])
            left, right = 0, 0
            while right < len(bkps) - 1:
                if bkps[right+1] - bkps[right] > 1000000:
                    extra_regions.append((chrom, max(0, bkps[left]-100000), bkps[right]+100000))
                    right += 1
                    left = right
                else:
                    right += 1
            if left < len(bkps):
                extra_regions.append((chrom, max(0, bkps[left]-100000), bkps[-1]+100000))
    # Segmentation based on CNV and SV
    segments, extra_segments = [], []
    cns = pd.read_csv(cns_fn, sep="\t")
    for (chrom, start, end) in [region] + extra_regions:
        # Find segment boundaries
        is_BFB_region = (chrom, start, end) == region
        bkps = SV_breakpoints.get(chrom if is_BFB_region else chrom+'_extra', [])
        cns_region = cns[(cns.chromosome == chrom) & (start <= cns.start) & (cns.end <= end)]
        CNV_boundaries = []
        if len(cns_region) > 0:
            CNV_boundaries = cns_region['start'].values.tolist()
            CNV_boundaries.append(int(cns_region.iloc[-1]['end']))
            CNV_boundaries = list(filter(lambda b: (b in bkps or -b in bkps) == False, CNV_boundaries))
        if CNV_segmentation:
            boundaries = list(set(CNV_boundaries + bkps + [start, end]))
        else:
            boundaries = list(set(bkps + [start, end]))
        boundaries.sort(key=abs)
        if is_BFB_region and bkps:
            max_pos = max([abs(bkp) for bkp in bkps])
            p_arm = max_pos < _lookup_chrom(centromere_dict, chrom, 'centromere data')
            i = 0
            j = len(boundaries) - 1
            if p_arm:
                while boundaries[i] not in bkps:
                    i += 1
            else:
                while boundaries[j] not in bkps:
                    j -= 1
            boundaries = boundaries[i:j+1]
            left, right = boundaries[0], boundaries[-1]
            if p_arm and left > 0:
                boundaries.insert(0, min(start, abs(left)-100000))
            elif not p_arm and right < 0:
                boundaries.append(max(end, abs(right)+100000))
        else:
            l, r = boundaries.index(start), boundaries.index(end)
            boundaries = boundaries[l:r+1]

        # Merge boundaries based on genomic distance 
        i = 0
        while len(boundaries) > 2 and i < len(boundaries) - 1:
            curr_bd, next_bd = boundaries[i], boundaries[i+1]
            if abs(next_bd) - abs(curr_bd) < bkp_distance:
                if curr_bd not in bkps and next_bd not in bkps:
                    boundaries.remove(next_bd)
                elif curr_bd not in bkps:
                    boundaries.remove(curr_bd)
                elif next_bd not in bkps:
                    boundaries.remove(next_bd)
                else:
                    i += 1
            else:
                i += 1
        # Merge segments based on copy numbers
        segment_list = []
        for bp1, bp2 in zip(boundaries[:-1], boundaries[1:]):
            pos1 = bp1 + 1 if bp1 > 0 else -bp1
            pos2 = bp2 if bp2 > 0 else -bp2 - 1
            if pos1 > pos2:
                pos1, pos2 = pos2, pos1
            segment_list.append((chrom, pos1, pos2))
        coverage_and_rc = [get_coverage_and_rc(bam_fn, segment) for segment in segment_list]
        cn = [round(2*c/normal_cov)-1 for (c, _) in coverage_and_rc]
        i = 0
        bkps_abs = [abs(bkp) for bkp in bkps]
        while i < len(segment_list) - 1:
            curr_cn, next_cn = cn[i], cn[i+1]
            cn_tolerance = next_cn // 10 + 1 if next_cn >= 3 else 0
            if abs(curr_cn - next_cn) <= cn_tolerance:
                curr_seg, next_seg = segment_list[i], segment_list[i+1]
                if curr_seg[2] not in bkps_abs and next_seg[1] not in bkps_abs:
                    new_seg = (curr_seg[0], curr_seg[1], next_seg[2])
                    segment_list[i] = new_seg
                    del segment_list[i+1]
                    (coverage, _) = get_coverage_and_rc(bam_fn, new_seg)
                    cn[i] = round(2*coverage/normal_cov)-1
                    del cn[i+1]
                    continue
            i += 1
        if is_BFB_region:
            # Remove segments with cn < min_cn and no foldback breakpoint
            max_pos = max([abs(bkp) for bkp in bkps])
            p_arm = max_pos < _lookup_chrom(centromere_dict, chrom, 'centromere data')
            if p_arm:
                j = len(segment_list) - 1
                while j >= 0 and -segment_list[j][1] not in bkps and segment_list[j][2] not in bkps:
                    j -= 1
                while j < len(segment_list) - 1 and cn[j] >= min_cn:
                    j += 1
                if -segment_list[j][1] not in bkps and segment_list[j][2] not in bkps and cn[j] < min_cn:
                    j -= 1
                segment_list = segment_list[:j+1]
                cn = cn[:j+1]
            else:
                i = 0
                while i < len(segment_list) and -segment_list[i][1] not in bkps and segment_list[i][2] not in bkps:
                    i += 1
                while i > 0 and cn[i] >= min_cn:
                    i -= 1
                if -segment_list[i][1] not in bkps and segment_list[i][2] not in bkps and cn[i] < min_cn:
                    i += 1
                segment_list = segment_list[i:]
                cn = cn[i:]
            segments += segment_list
        else:
            extra_segments += segment_list
    return segments, extra_segments

def compute_bfb_scores(cn0, lf0, rf0, BFB_strings, multiplicity, logger,
                       observed_cn=None, normal_cov=None, silent=False):
    """
    Score BFB candidate strings against segment CN and foldback counts.

    Parameters
    ----------
    cn0 : list of int
        Expected integer copy number per segment.
    lf0, rf0 : list of int
        Expected left/right foldback counts per segment.
    BFB_strings : list of list[int]
        Candidate repeat-unit BFB strings to score.
    multiplicity : int
        Number of copies of each unit, alternating with its reverse complement.
    logger : logging.Logger
        Logger for reporting scores.
    observed_cn : list of float, optional
        Observed float copy number per segment.
        If None, the CN divergence term is omitted.
    normal_cov : float, optional
        Normal (diploid) coverage. If provided, weights are applied to
        CN discrepancy and foldback distance when normal_cov < 7.
    silent : bool, optional
        If True, suppress print statements.

    Returns
    -------
    list of float
        Scores for valid BFB strings in input order (lower is better).
    """
    _, scores = _score_bfb_candidates(cn0, lf0, rf0, BFB_strings, multiplicity, logger,
                                      observed_cn=observed_cn, normal_cov=normal_cov,
                                      silent=silent)
    return scores


def _score_bfb_candidates(cn0, lf0, rf0, BFB_strings, multiplicity, logger,
                          observed_cn=None, normal_cov=None, silent=False):
    valid_strings = []
    scores = []
    num_segments = len(cn0)
    for idx, BFB_string in enumerate(BFB_strings):
        logger.info('----------------------------------------')
        if not check_BFB_string(BFB_string):
            logger.warning(f'BFB string {idx+1} is not a valid BFB sequence; skipping.')
            continue

        logger.info(f'Scores for BFB string {idx+1}')
        # Calculate CN and foldback vectors for the BFB string
        cn = [0] * num_segments
        lf = [0] * len(lf0)
        rf = [0] * len(rf0)
        for i in range(len(BFB_string) - 1):
            seg1, seg2 = BFB_string[i], BFB_string[i+1]
            cn[abs(seg1)-1] += 1
            if abs(seg1) == abs(seg2):
                if seg1 > 0 and seg2 < 0:
                    rf[abs(seg1)-1] += 1
                elif seg1 < 0 and seg2 > 0:
                    lf[abs(seg1)-1] += 1
        cn[abs(BFB_string[-1])-1] += 1

        # Scale by multiplicity
        cn = [c * multiplicity for c in cn]
        lf = [c * multiplicity for c in lf]
        rf = [c * multiplicity for c in rf]

        if multiplicity > 1:
            first, last = BFB_string[0], BFB_string[-1]
            # S -> rc(S) folds at the last segment of S.
            last_join_counts = rf if last > 0 else lf
            last_join_counts[abs(last) - 1] += multiplicity // 2
            # rc(S) -> S folds at the first segment of S.
            first_join_counts = lf if first > 0 else rf
            first_join_counts[abs(first) - 1] += (multiplicity - 1) // 2

        # 1. CN discrepancy score (predicted integer CN vs expected integer CN)
        cn_score = sum(abs(cn0[i] - cn[i]) / cn[i] if cn[i] > 0 else abs(cn0[i] - cn[i])
                       for i in range(len(cn)))
        if normal_cov is not None and normal_cov < 7:
            cn_score *= 0.5
            logger.info(f'CN discrepancy (weight = 0.5 due to low coverage): {cn_score}')
        else:
            logger.info(f'CN discrepancy: {cn_score}')

        # 2. Foldback Euclidean distance
        fb_dist = sum((lf0[i] - lf[i])**2 + (rf0[i] - rf[i])**2 for i in range(num_segments))**0.5 / num_segments
        if normal_cov is not None and normal_cov < 7:
            fb_dist *= 0.3
            logger.info(f'Foldback Euclidean distance (weight = 0.3 due to low coverage): {fb_dist}')
        else:
            logger.info(f'Foldback Euclidean distance: {fb_dist}')

        # 3. Missing foldback penalty
        missing_fb_score = 0
        for i in range(num_segments):
            if lf0[i] == 0 and lf[i] != 0:
                missing_fb_score += 0.5 * lf[i]
            if rf0[i] == 0 and rf[i] != 0:
                missing_fb_score += 0.5 * rf[i]
        fb_count = sum(1 for x in lf0 if x > 0) + sum(1 for x in rf0 if x > 0)
        if fb_count < 2:
            missing_fb_score += 2
        logger.info(f'Missing foldback score: {missing_fb_score}' + 
                    (f' (add penalty of 2 for foldback count < 2)' if fb_count < 2 else ''))

        # 4. CN divergence score (observed float CN vs expected integer CN)
        cn_divergence = 0
        if observed_cn is not None:
            cn_divergence = sum(abs(observed_cn[i] - cn0[i]) / cn0[i] if cn0[i] > 0 
                                else abs(observed_cn[i] - cn0[i]) for i in range(num_segments))
        if num_segments < 2:
            cn_divergence += 2
        logger.info(f'CN divergence score: {cn_divergence}' + 
                    (f' (add penalty of 2 for segment count < 2)' if num_segments < 2 else ''))

        total_score = cn_score + fb_dist + missing_fb_score + cn_divergence
        label = print_BFB_string(BFB_string, print_to_console=False)
        logger.info(f'BFB string {idx+1}: {label}')
        logger.info(f'Total score: {total_score}')
        cn_div_str = f", cn_div={cn_divergence:.4f}" if observed_cn is not None else ""
        if not silent:
            logger.info(f'BFB {idx+1}: score={total_score:.4f}  (CN={cn_score:.4f}, fb={fb_dist:.4f}, miss_fb={missing_fb_score:.4f}{cn_div_str})  {label}')
        valid_strings.append(BFB_string)
        scores.append(total_score)

    return valid_strings, scores

def _add_stream_handler(logger):
    """Attach a stdout StreamHandler to logger if none is present."""
    if not any(isinstance(h, logging.StreamHandler) and not isinstance(h, logging.FileHandler)
               for h in logger.handlers):
        sh = logging.StreamHandler()
        sh.setLevel(logging.DEBUG)
        sh.setFormatter(logging.Formatter('[%(name)s:%(levelname)s]\t%(message)s'))
        logger.addHandler(sh)

def _short_error(err, solver=None):
    message = str(err).strip()
    if not message:
        return repr(err)

    # License variables may contain credentials or, for MOSEK, the entire
    # license text. Never allow their values to be copied into a log message.
    mosek_license = os.environ.get('MOSEKLM_LICENSE_FILE', '')
    if solver in (None, 'mosek') and 'START_LICENSE' in mosek_license[:256].upper():
        return 'license configuration rejected (details redacted)'
    variables = {
        'gurobi': ('GRB_LICENSE_FILE',),
        'mosek': ('MOSEKLM_LICENSE_FILE',),
    }.get(solver, ('GRB_LICENSE_FILE', 'MOSEKLM_LICENSE_FILE'))
    for variable in variables:
        value = os.environ.get(variable)
        if value:
            message = message.replace(value, f'${variable}')
    if 'START_LICENSE' in message.upper():
        return 'license configuration rejected (details redacted)'
    return message.splitlines()[0]


def _error_code(err):
    """Return a solver exception's numeric error code when it exposes one."""
    code = getattr(err, 'errno', None)
    try:
        return int(code)
    except (TypeError, ValueError):
        return None


def _looks_like_gurobi_unavailable(err):
    if _error_code(err) in _GUROBI_UNAVAILABLE_ERROR_CODES:
        return True
    err_msg = str(err).lower()
    return any(term in err_msg for term in _GUROBI_UNAVAILABLE_TERMS)


def _looks_like_mosek_unavailable(err):
    if _error_code(err) in _MOSEK_LICENSE_ERROR_CODES:
        return True
    err_msg = str(err).lower()
    return any(term in err_msg for term in _MOSEK_UNAVAILABLE_TERMS)


def _gurobi_availability_error():
    """Return None when Gurobi can check out a license, otherwise an error string."""
    env = None
    try:
        import gurobipy as gp
    except ImportError:
        return _GUROBI_MISSING_IMPORT

    try:
        env = gp.Env(empty=True)
        env.setParam('OutputFlag', 0)
        env.start()
    except Exception as exc:
        return _short_error(exc, solver='gurobi')
    finally:
        if env is not None:
            try:
                env.dispose()
            except Exception:
                pass

    return None


def _mosek_license_configured():
    """Check supported MOSEK license locations without reading license data."""
    configured = os.environ.get('MOSEKLM_LICENSE_FILE', '').strip()
    if not configured:
        return os.path.isfile(os.path.expanduser('~/mosek/mosek.lic'))

    # MOSEK accepts inline license text, token servers (@host or port@host),
    # and search lists separated by the platform path separator. FlexNet also
    # accepts a directory containing license files; this is how AmpliconSuite
    # mounts /home/mosek/ into its containers.
    if 'START_LICENSE' in configured[:256].upper():
        return True

    for entry in configured.split(os.pathsep):
        entry = entry.strip()
        if not entry:
            continue
        server_prefix = entry.split('@', 1)[0] if '@' in entry else None
        if entry.startswith('@') or (server_prefix and server_prefix.isdigit()):
            return True

        try:
            path = os.path.expanduser(entry)
            if os.path.isfile(path):
                return True
            if os.path.isdir(path):
                if os.path.isfile(os.path.join(path, 'mosek.lic')):
                    return True
                with os.scandir(path) as entries:
                    if any(item.is_file() and item.name.lower().endswith('.lic')
                           for item in entries):
                        return True
        except (OSError, RuntimeError):
            continue
    return False


def _mosek_available():
    try:
        import mosek  # noqa: F401
    except ImportError:
        return False
    return _mosek_license_configured()


def _detect_solver_with_gurobi_error():
    gurobi_error = _gurobi_availability_error()
    if gurobi_error is None:
        return 'gurobi', None
    if _mosek_available():
        return 'mosek', gurobi_error
    return 'cbc', gurobi_error


def _detect_non_gurobi_solver():
    return 'mosek' if _mosek_available() else 'cbc'


def detect_solver() -> str:
    """Return 'gurobi' if a Gurobi license can be checked out,
    otherwise 'mosek' if available, otherwise 'cbc'."""
    solver, _ = _detect_solver_with_gurobi_error()
    return solver


def _resolve_solver(solver, logger, warn=True):
    if solver is not None:
        return solver, False

    solver, gurobi_error = _detect_solver_with_gurobi_error()
    if warn and solver != 'gurobi' and gurobi_error != _GUROBI_MISSING_IMPORT:
        logger.warning(
            f'Gurobi unavailable during solver autodetection ({gurobi_error}); '
            f'using {solver.upper()} solver.'
        )
    return solver, True


def _solve_bfb_ilp(cn, lf, rf, start_segment, solver, multiple,
                   threads=8, log_file=None, verbose=False, score_fn=None,
                   min_lp_bound=_DEFAULT_LP_BOUND, auto_solver=False, warn=True, read_paths=None, *, multiplicity=1,
                   max_time=DEFAULT_MAX_TIME):
    logger = logging.getLogger('BFBArchitect')
    deadline = None if max_time is None else time.monotonic() + max_time
    seconds = max_time

    def _run(cur_solver):
        if multiple and cur_solver != 'gurobi' and warn:
            logger.warning(
                f'--multiple requires Gurobi solution pools; continuing with '
                f'single-solution {cur_solver.upper()} reconstruction.'
            )
        cutoff = min_lp_bound
        if cutoff is _DEFAULT_LP_BOUND:
            cutoff = _SEARCH_LP_BOUND if multiple or read_paths else None
        native_log = str(Path(log_file).with_suffix('.gurobi.log')) if log_file and cur_solver == 'gurobi' else None
        return reconstruct_endpoint(
            cn, lf, rf, start_segment, multiplicity, cur_solver,
            threads=threads, log_file=native_log, verbose=verbose, read_paths=read_paths,
            pool_solutions=50 if multiple and cur_solver == 'gurobi' else 1,
            min_lp_bound=cutoff, score_fn=score_fn, max_time=seconds,
        )

    current_solver = solver
    while True:
        try:
            return _run(current_solver)
        except Exception as exc:
            if not auto_solver:
                raise
            if current_solver == 'gurobi' and _looks_like_gurobi_unavailable(exc):
                fallback_solver = _detect_non_gurobi_solver()
            elif current_solver == 'mosek' and _looks_like_mosek_unavailable(exc):
                fallback_solver = 'cbc'
            else:
                raise
            if deadline is not None:
                # The next solver gets only the time that is left.
                seconds = deadline - time.monotonic()
                if seconds <= 0:
                    raise

            if warn:
                logger.warning(
                    f'{current_solver.title()} unavailable '
                    f'({_short_error(exc, solver=current_solver)}); '
                    f'retrying with {fallback_solver.upper()} solver.'
                )
            current_solver = fallback_solver

def write_bfb_graph(output_fn, new_segments, SVs, sv_info):
    """Write a BFB graph file from pre-segmented data."""
    with open(output_fn, 'w') as f:
        _write_bfb_output_header(f)
        f.write('SequenceEdge: StartPosition, EndPosition, PredictedCN, AverageCoverage, Size, NumberReadsMapped\n')
        for seg in new_segments:
            size = seg[2] - seg[1] + 1
            f.write(f'sequence\t{seg[0]}:{seg[1]}-\t{seg[0]}:{seg[2]}+\t{seg[3] - 1}\t{seg[4]}\t{size}\t{seg[5]}\n')
        f.write('BreakpointEdge: StartPosition->EndPosition, PredictedCN, NumberOfReadPairs\n')
        for i in range(1, len(new_segments)):
            seg1, seg2 = new_segments[i-1], new_segments[i]
            if seg1[0] != seg2[0] or seg1[2]+1 != seg2[1]:
                continue
            cn = min(seg1[3] - 1, seg2[3] - 1)
            read_count = int((seg1[5] + seg2[5]) / 2)
            f.write(f'concordant\t{seg1[0]}:{seg1[2]}+->{seg2[0]}:{seg2[1]}-\t{cn}\t{read_count}\n')
        for sv in SVs:
            f.write(f'discordant\t{sv}\t{sv_info[sv][0]}\t{sv_info[sv][1]}\n')

def write_bfb_cycles(output_fn, new_segments, BFB_strings, scores, multiplicity, read_paths=None):
    """Write a BFB cycles file from pre-segmented data."""
    read_paths = normalize_read_paths(read_paths, len(new_segments))
    BFB_strings = list(BFB_strings)
    valid_candidates = [(i, sequence) for i, sequence in enumerate(BFB_strings)
                        if check_BFB_string(sequence)]
    if len(scores) == len(BFB_strings):
        scores = [scores[i] for i, _ in valid_candidates]
    elif len(scores) != len(valid_candidates):
        raise ValueError('Expected one score per BFB candidate or per valid BFB candidate')
    segments = [(seg[0], seg[1], seg[2]) for seg in new_segments]
    intervals = []
    chrom, start, end = segments[0]
    for next_chrom, next_start, next_end in segments[1:]:
        if next_chrom == chrom and next_start == end + 1:
            end = next_end
        else:
            intervals.append((chrom, start, end))
            chrom, start, end = next_chrom, next_start, next_end
    intervals.append((chrom, start, end))
    with open(output_fn, 'w') as f:
        _write_bfb_output_header(f)
        for i, (chrom, start, end) in enumerate(intervals):
            f.write(f'Interval\t{i+1}\t{chrom}\t{start}\t{end}\n')
        f.write('List of cycle segments\n')
        for i, (chrom, start, end) in enumerate(segments):
            f.write(f'Segment\t{i+1}\t{chrom}\t{start}\t{end}\n')
        f.write('List of read-supported subpath constraints\n' if read_paths else 'List of longest subpath constraints\n')
        if read_paths:
            all_satisfied = set()
            for _, sequence in valid_candidates:
                all_satisfied.update(read_path_metrics(sequence, read_paths)['satisfied'])
            for pi, constraint in enumerate(read_paths, 1):
                tokens = ','.join(f'{abs(seg)}{"+" if seg > 0 else "-"}' for seg in constraint.segments)
                status = 'Satisfied' if pi in all_satisfied else 'Unsatisfied'
                f.write(f'Path constraint {pi}\t{tokens}\tSupport={constraint.support}\t{status}\n')
        for (i, BFB_string), score in zip(valid_candidates, scores):
            path = [f'{seg}+' if seg > 0 else f'{-seg}-' for seg in BFB_string]
            satisfied, support_fields = '', ''
            if read_paths:
                metrics = read_path_metrics(BFB_string, read_paths)
                satisfied = ','.join(map(str, metrics['satisfied']))
                support_fields = (f";Read_path_support_satisfied={metrics['support_satisfied']}"
                                  f";Read_path_support_total={metrics['support_total']}")
            f.write(f"Path={i+1};Copy_count=1;Segments={','.join(path)};Path_constraints_satisfied={satisfied};Score={score};Multiplicity={multiplicity}{support_fields}\n")

def trim_background_segments(new_segments, cn, lf, rf):
    """Strip leading and trailing segments with cn <= 0 (non-amplified background)."""
    while new_segments and cn[0] <= 0:
        new_segments, cn, lf, rf = new_segments[1:], cn[1:], lf[1:], rf[1:]
    while new_segments and cn[-1] <= 0:
        new_segments, cn, lf, rf = new_segments[:-1], cn[:-1], lf[:-1], rf[:-1]
    return new_segments, cn, lf, rf

def _reverse_polarity_vectors(cn, lf, rf):
    """Return CN/LF/RF vectors in the opposite reference polarity."""
    return cn[::-1], rf[::-1], lf[::-1]

def _map_reverse_polarity_string(BFB_string, segment_count):
    """Map a reverse-polarity solver path back to original segment numbering."""
    return [
        -(segment_count - abs(seg) + 1) if seg > 0 else (segment_count - abs(seg) + 1)
        for seg in BFB_string
    ]

def _read_paths_for_solver(read_paths, segment_count, reverse_polarity):
    paths = normalize_read_paths(read_paths, segment_count)
    if reverse_polarity:
        paths = normalize_read_paths([ReadPath(tuple(_map_reverse_polarity_string(p.segments, segment_count)), p.support) for p in paths])
    return paths


def _log_read_path_support(strings, read_paths, logger):
    if read_paths:
        for i, sequence in enumerate(strings, 1):
            metrics = read_path_metrics(sequence, read_paths)
            logger.info('Path %d: read support %d/%d; satisfied %d/%d read-path constraints.',
                        i, metrics['support_satisfied'], metrics['support_total'],
                        len(metrics['satisfied']), metrics['constraints'])


def _choose_multiplicity(cn, lf, rf):
    """Choose the smallest positive integer that fits within 12 timesteps."""
    multiplicity = 1
    while endpoint_timesteps(cn, lf, rf, multiplicity) > 12:
        multiplicity += 1
    return multiplicity


def reconstruct_bfb(new_segments, cn, lf, rf, centromere_pos, solver=None, multiple=False,
                    verbose=False, log_file=None, silent=False, threads=8, track_solve=False,
                    min_lp_bound=_DEFAULT_LP_BOUND, reverse_polarity=False, read_paths=None,
                    max_time=DEFAULT_MAX_TIME):
    """
    Reconstruct BFB sequences from pre-segmented copy-number and foldback data.

    Optional ReadPath evidence refers to final segment IDs and breaks primary
    CN/foldback objective ties. Read support does not alter the returned scores.
    max_time limits the ILP, in seconds. A reconstruction that reaches it may differ between runs.
    """
    logger = logging.getLogger('BFBArchitect')
    old_level = logger.level
    if silent:
        logger.setLevel(logging.WARNING)
    elif verbose:
        _add_stream_handler(logger)

    try:
        solver, auto_solver = _resolve_solver(solver, logger, warn=not silent)
        read_paths = normalize_read_paths(read_paths, len(new_segments))
        solve_paths = _read_paths_for_solver(read_paths, len(new_segments), reverse_polarity)
        cn0, lf0, rf0 = cn[:], lf[:], rf[:]
        solve_cn, solve_lf, solve_rf = cn[:], lf[:], rf[:]
        if reverse_polarity:
            solve_cn, solve_lf, solve_rf = _reverse_polarity_vectors(cn, lf, rf)
        max_pos = max(seg[2] for seg in new_segments)
        start_segment = -len(new_segments) if max_pos < centromere_pos else 1
        multiplicity = _choose_multiplicity(solve_cn, solve_lf, solve_rf)
        logger.info(f'Solver: {solver}')
        logger.info(f'Reverse polarity: {reverse_polarity}')
        logger.info(f'Start segment: {start_segment}')
        logger.info(f'cn0: {cn0}')
        logger.info(f'lf0: {lf0}')
        logger.info(f'rf0: {rf0}')
        if reverse_polarity:
            logger.info(f'reverse_cn0: {solve_cn}')
            logger.info(f'reverse_lf0: {solve_lf}')
            logger.info(f'reverse_rf0: {solve_rf}')
        logger.info(f'Multiplicity: {multiplicity}')
        if not silent:
            polarity_label = ", reverse_polarity=True" if reverse_polarity else ""
            logger.info(f"Reconstructing BFB sequences using ILP (solver={solver}, multiplicity={multiplicity}{polarity_label})...")
        _verbose = verbose if not silent else False
        _score_fn = None
        if (multiple or solve_paths) and (_verbose or track_solve) and solver == 'gurobi':
            _null_log = logging.getLogger('_bfb_score_null')
            _null_log.addHandler(logging.NullHandler())
            _cn0, _lf0, _rf0, _mult = solve_cn[:], solve_lf[:], solve_rf[:], multiplicity
            _score_fn = lambda s: (compute_bfb_scores(_cn0, _lf0, _rf0, [s], _mult,
                                                      _null_log, silent=True) or [float('inf')])[0]
        BFB_strings, obj_val = _solve_bfb_ilp(
            solve_cn, solve_lf, solve_rf, start_segment,
            solver=solver, multiple=multiple, threads=threads,
            log_file=log_file, verbose=_verbose, score_fn=_score_fn,
            min_lp_bound=min_lp_bound, auto_solver=auto_solver,
            warn=not silent, read_paths=solve_paths, multiplicity=multiplicity,
            max_time=max_time)
        logger.info(f'ILP objective value: {obj_val}')
        if reverse_polarity:
            BFB_strings = [
                _map_reverse_polarity_string(BFB_string, len(new_segments))
                for BFB_string in BFB_strings
            ]
        BFB_strings, scores = _score_bfb_candidates(
            cn0, lf0, rf0, BFB_strings, multiplicity, logger,
            observed_cn=[seg[3] - 1 for seg in new_segments], silent=silent)
        _log_read_path_support(BFB_strings, read_paths, logger)
        return BFB_strings, scores, multiplicity
    finally:
        if silent:
            logger.setLevel(old_level)

def reconstruct_bfb_from_bam(bam_fn, cns_fn, region, output_prefix, segmentation=False, deletion=False, coverage=None, multiple=False, no_expansion=False, min_sv_cn=0.75, min_mapq=20, solver=None, centromere_dict=None, verbose=False, threads=8, min_lp_bound=_DEFAULT_LP_BOUND, reverse_polarity=False, *, use_read_paths=False, cnr_fn=None, max_time=DEFAULT_MAX_TIME):
    if centromere_dict is None:
        centromere_dict = CHR_CENTRO
    log_file = f'{output_prefix}.log'
    logger = create_logger('BFBArchitect', log_file)
    if verbose:
        _add_stream_handler(logger)
    solver, auto_solver = _resolve_solver(solver, logger)
    start_time = time.time()
    logger.info(f'Command: python {Path(__file__).resolve()} --bam {bam_fn} --cns {cns_fn} --region {region} --output_prefix {output_prefix}' +
                 (' --segmentation' if segmentation else '') + (' --deletion' if deletion else '') + (' --coverage ' + str(coverage) if coverage != None else '') +
                 (' --multiple' if multiple else '') + (' --no_expansion' if no_expansion else '') + (f' --min_sv_cn {min_sv_cn}' if min_sv_cn != 0.75 else '') + 
                 (f' --min_mapq {min_mapq}' if min_mapq != 20 else '') + (' --reverse_polarity' if reverse_polarity else '') +
                 (' --path-constraints' if use_read_paths else '') + (f' --cnr {cnr_fn}' if cnr_fn else ''))
    normal_cov = get_normal_coverage(cns_fn, bam_fn, cnr_fn) if coverage is None else coverage
    if not math.isfinite(normal_cov) or normal_cov <= 0:
        raise ValueError('Normal coverage must be positive and finite.')
    logger.info(f'Normal coverage: {normal_cov}')
    if min_sv_cn * normal_cov / 2 < 3:
        min_sv_cn = 6 / normal_cov
        logger.info(f'Adjusted minimum copy number for SV calling to {min_sv_cn} to ensure at least 3 supporting reads based on normal coverage.')
    else:
        logger.info(f'Minimum copy number for SV calling: {min_sv_cn}')
    logger.info(f'Minimum number of supporting reads for SV calling: {min_sv_cn * normal_cov / 2}')
    # Parse the amplified region
    chrom = region.split(':')[0]
    start = int(region.split(':')[1].split('-')[0])
    end = int(region.split('-')[1])
    region = (chrom, start, end)
    if no_expansion == False:
        region = expand_amplicon_region(bam_fn, normal_cov, (chrom, start, end), centromere_dict=centromere_dict)
    logger.info(f'Amplified region: {region[0]}:{region[1]}-{region[2]}')
    # Call SVs from the amplified region
    logger.info("Calling SVs in the amplified region...")
    output_read_fn = None if output_prefix == None else f'{output_prefix}_reads.txt'
    if output_read_fn != None:
        output_file = open(output_read_fn, 'w')
        output_file.close()
    SVs = call_SVs(bam_fn, region, min_mapq=min_mapq, normal_cov=normal_cov, output_fn=output_read_fn, min_cn = min_sv_cn)
    logger.info(f'Saved structural variants to {output_prefix}_reads.txt.')
    has_foldback_boundary = any(
        sv.type == 'FBI' and sv.is_in_region(region)[0 if sv.strand1 == '-' else 1]
        for sv in SVs
    )
    if not has_foldback_boundary:
        logger.info('No foldback inversion found in this region. ')
        exit(0)
    # Segmentation 
    logger.info("Segmenting the amplicon region...")
    segments, extra_segments = segment_region(cns_fn, bam_fn, region, SVs, normal_cov, min_cn=4, CNV_segmentation=segmentation, centromere_dict=centromere_dict)
    # CNV calling 
    coverage_and_rc = [get_coverage_and_rc(bam_fn, segment) for segment in segments]
    cn = [max(0, round(2*c/normal_cov)-1) for (c, _) in coverage_and_rc]
    # Restimate segment CN based on deletions
    if deletion:
        logger.info("Handling deletions...")
        for i, segment in enumerate(segments):
            missing_bases = 0
            deletion_length = 0
            (chrom, start, end) = segment
            for sv, count in SVs.items():
                if sv.TST == False and sv.type == 'DEL' and sv.chrom1 == chrom and abs(sv.bp1 - sv.bp2) <= 10000000:
                    del_start, del_end = sv.bp1, sv.bp2
                    if del_end < start or del_start > end:
                        continue
                    overlap_start = max(start, del_start)
                    overlap_end = min(end, del_end)
                    missing_bases += (overlap_end - overlap_start + 1) * count
                    deletion_length += overlap_end - overlap_start + 1
            if missing_bases > 0:
                segment_length = end - start + 1
                coverage_and_rc[i] = ((segment_length * coverage_and_rc[i][0] + missing_bases) / (segment_length), coverage_and_rc[i][1])
                cn[i] = round(coverage_and_rc[i][0] * 2 / normal_cov) - 1
    # Get vectors for CN, left foldbacks, and right foldbacks
    l_bp, r_bp = [bp1 for (_, bp1, _) in segments], [bp2 for (_, _, bp2) in segments]
    lf, rf = [0 for _ in range(len(cn))], [0 for _ in range(len(cn))]
    for sv, count in SVs.items():
        if sv.type != 'FBI':
            continue
        flag1, flag2 = sv.is_in_region(region)
        if sv.strand1 == '-' and flag1:
            breakpoint, boundaries, counts, sv_chrom = sv.bp1, l_bp, lf, sv.chrom1
        elif sv.strand1 == '+' and flag2:
            breakpoint, boundaries, counts, sv_chrom = sv.bp2, r_bp, rf, sv.chrom2
        else:
            continue
        if breakpoint not in boundaries:
            if any(chrom == sv_chrom and start <= breakpoint <= end
                   for chrom, start, end in segments):
                raise ValueError(f'Foldback breakpoint {sv} lies inside a retained BFB segment but is not a segment boundary')
            # Segmentation may trim a low-CN flank that still has called SVs.
            logger.warning('Ignoring foldback outside retained BFB segments: %s', sv)
            continue
        counts[boundaries.index(breakpoint)] += round(2*count/normal_cov)
    read_paths = read_paths_from_bam(bam_fn, segments, min_mapq=min_mapq) if use_read_paths else []
    if use_read_paths and min_lp_bound is _DEFAULT_LP_BOUND:
        min_lp_bound = _SEARCH_LP_BOUND  # read-path mode has this limit even when no usable reads are found
    solve_paths = _read_paths_for_solver(read_paths, len(segments), reverse_polarity)
    cn0, lf0, rf0 = cn[:], lf[:], rf[:]
    solve_cn, solve_lf, solve_rf = cn[:], lf[:], rf[:]
    if reverse_polarity:
        solve_cn, solve_lf, solve_rf = _reverse_polarity_vectors(cn, lf, rf)
    max_pos = max(l_bp + r_bp)
    start_segment = -len(segments) if max_pos < _lookup_chrom(centromere_dict, chrom, 'centromere data') else 1
    multiplicity = _choose_multiplicity(solve_cn, solve_lf, solve_rf)
    logger.info(f'Reverse polarity: {reverse_polarity}')
    logger.info(f'Start segment: {start_segment}')
    logger.info(f'cn0: {cn0}')
    logger.info(f'lf0: {lf0}')
    logger.info(f'rf0: {rf0}')
    if reverse_polarity:
        logger.info(f'reverse_cn0: {solve_cn}')
        logger.info(f'reverse_lf0: {solve_lf}')
        logger.info(f'reverse_rf0: {solve_rf}')
    logger.info(f'Multiplicity: {multiplicity}')
    polarity_label = ", reverse_polarity=True" if reverse_polarity else ""
    logger.info(f"Reconstructing BFB sequences using ILP (solver={solver}, multiplicity={multiplicity}{polarity_label})...")
    BFB_strings, obj_val = _solve_bfb_ilp(
        solve_cn, solve_lf, solve_rf, start_segment,
        solver=solver, multiple=multiple, threads=threads,
        log_file=log_file, verbose=verbose, min_lp_bound=min_lp_bound,
        auto_solver=auto_solver, read_paths=solve_paths, multiplicity=multiplicity,
        max_time=max_time)
    logger.info(f'ILP objective value: {obj_val}')
    if reverse_polarity:
        BFB_strings = [
            _map_reverse_polarity_string(BFB_string, len(segments))
            for BFB_string in BFB_strings
        ]
    coverage_vals = [c for (c, _) in coverage_and_rc]
    BFB_strings, scores = _score_bfb_candidates(
        cn0, lf0, rf0, BFB_strings, multiplicity, logger,
        observed_cn=[2*c/normal_cov - 1 for c in coverage_vals], normal_cov=normal_cov)
    _log_read_path_support(BFB_strings, read_paths, logger)
    if output_prefix != None:
        all_segments = segments + extra_segments
        full_segments = []
        for i, (chrom, start, end) in enumerate(all_segments):
            if i < len(segments):
                cov, rc = coverage_and_rc[i]
            else:
                cov, rc = get_coverage_and_rc(bam_fn, (chrom, start, end))
            full_segments.append((chrom, start, end, 2*cov/normal_cov, cov, rc))
        sv_info = {sv: (round(2*count/normal_cov), count) for sv, count in SVs.items()}
        write_bfb_graph(f'{output_prefix}_graph.txt', full_segments, SVs, sv_info)
        logger.info(f'Generated {output_prefix}_graph.txt file.')
        write_bfb_cycles(f'{output_prefix}_cycles.txt', full_segments, BFB_strings, scores, multiplicity, read_paths=read_paths)
        logger.info(f'Generated {output_prefix}_cycles.txt file.')
    logger.info(f'Total time: {time.time() - start_time} seconds')

def reconstruct_bfb_from_graph(graph_fn, centromere_dict=None, solver=None,
                               multiple=False, whole_graph=False, region=None,
                               verbose=False, log_file=None, silent=False, threads=8,
                               track_solve=False, min_lp_bound=_DEFAULT_LP_BOUND,
                               max_graph_segments=100,
                               max_whole_graph_segments=None,
                               deletion=False, reverse_polarity=False, max_time=DEFAULT_MAX_TIME):
    """
    Reconstruct BFB sequences from an AA-format _graph.txt file.

    max_time limits the ILP of each region, in seconds.
    """
    if __package__:
        from bfbarchitect.graph_input import (find_bfb_candidate_regions,
                                               subsect_graph_for_region,
                                               whole_graph_as_region)
    else:
        from graph_input import (find_bfb_candidate_regions,
                                  subsect_graph_for_region,
                                  whole_graph_as_region)
    if centromere_dict is None:
        centromere_dict = CHR_CENTRO
    logger = logging.getLogger('BFBArchitect')
    if max_whole_graph_segments is not None:
        max_graph_segments = max_whole_graph_segments
    results = []
    if whole_graph:
        new_segments, cn, lf, rf, svs_list, sv_info, primary_chrom = whole_graph_as_region(
            graph_fn, centromere_dict=centromere_dict, verbose=verbose if not silent else False,
            max_primary_segments=max_graph_segments, report_skips=not silent,
            deletion=deletion)
        if not new_segments and not silent:
            logger.info('No whole-graph BFB region reconstructed from the graph file.')
        if new_segments:
            region = (primary_chrom, new_segments[0][1], new_segments[-1][2])
            if not silent:
                logger.info(f'Processing whole graph as single region: {region[0]}:{region[1]}-{region[2]}')
            BFB_strings, scores, multiplicity = reconstruct_bfb(
                new_segments, cn, lf, rf,
                centromere_dict.get(primary_chrom, 0),
                solver=solver, multiple=multiple, verbose=verbose, log_file=log_file, silent=silent,
                threads=threads, track_solve=track_solve, min_lp_bound=min_lp_bound,
                reverse_polarity=reverse_polarity, max_time=max_time)
            results.append({
                'region': region,
                'new_segments': new_segments,
                'bfb_strings': BFB_strings,
                'scores': scores,
                'multiplicity': multiplicity,
                'reverse_polarity': reverse_polarity,
                'svs': svs_list,
                'sv_info': sv_info,
            })
    else:
        if region is not None:
            regions = [region]
        else:
            regions = find_bfb_candidate_regions(graph_fn, deletion=deletion)
            if not regions:
                if not silent:
                    logger.info('No BFB candidate regions found in the graph file.')
                return results
            if not silent:
                logger.info(f'Found {len(regions)} BFB candidate region(s): '
                            + ', '.join(f'{r[0]}:{r[1]}-{r[2]}' for r in regions))
        region_data = subsect_graph_for_region(
            graph_fn, regions, verbose=verbose if not silent else False,
            max_segments=max_graph_segments, report_skips=not silent,
            deletion=deletion)
        for i, (cur_region, data) in enumerate(zip(regions, region_data)):
            if data is None:
                continue
            new_segments, cn, lf, rf, region_svs, sv_info = data
            chrom = cur_region[0]
            new_segments, cn, lf, rf = trim_background_segments(new_segments, cn, lf, rf)
            if not new_segments:
                continue
            if not silent:
                logger.info(f'Processing region {i+1}: {chrom}:{cur_region[1]}-{cur_region[2]}')
            BFB_strings, scores, multiplicity = reconstruct_bfb(
                new_segments, cn, lf, rf,
                centromere_dict.get(chrom, 0),
                solver=solver, multiple=multiple, verbose=verbose, log_file=log_file, silent=silent,
                threads=threads, track_solve=track_solve, min_lp_bound=min_lp_bound,
                reverse_polarity=reverse_polarity, max_time=max_time)
            results.append({
                'region': cur_region,
                'new_segments': new_segments,
                'bfb_strings': BFB_strings,
                'scores': scores,
                'multiplicity': multiplicity,
                'reverse_polarity': reverse_polarity,
                'svs': region_svs,
                'sv_info': sv_info,
            })
    return results

def _resolve_cnr_file(cns_file=None, cnr_file=None):
    if cnr_file is not None:
        if not Path(cnr_file).is_file():
            raise FileNotFoundError(f'CNVkit .cnr file not found: {cnr_file}')
        return cnr_file
    if cns_file is not None:
        companion = Path(cns_file).with_suffix('.cnr')
        if companion.is_file():
            return str(companion)
    return None


def _plot_reconstruction(output_prefix, *, cnr_file, gene, multiple, centromere_dict):
    if __package__:
        from bfbarchitect.BFBVisualizer import visualize_BFB
    else:
        from BFBVisualizer import visualize_BFB
    try:
        visualize_BFB(
            cycle_file=f'{output_prefix}_cycles.txt',
            graph_file=f'{output_prefix}_graph.txt',
            cnr_file=cnr_file,
            output_prefix=output_prefix,
            gene_annotation=gene,
            multiple=multiple,
            centromere_dict=centromere_dict,
            fallback_to_graph=True,
        )
    except (OSError, ValueError, KeyError) as exc:
        logging.getLogger('BFBArchitect').warning('Could not plot %s: %s', output_prefix, exc)


def run_bfb_from_graph(graph_fn, output_prefix, multiple=False, solver=None,
                       whole_graph=False, region=None, gene=None,
                       centromere_dict=None, verbose=False, threads=8, min_lp_bound=_DEFAULT_LP_BOUND,
                       max_graph_segments=100, max_whole_graph_segments=None,
                       deletion=False, reverse_polarity=False, *, cnr_file=None, plot=True,
                       max_time=DEFAULT_MAX_TIME):
    """CLI entry point to reconstruct BFB sequences from an AA-format _graph.txt file."""
    if centromere_dict is None:
        centromere_dict = CHR_CENTRO
    if max_whole_graph_segments is not None:
        max_graph_segments = max_whole_graph_segments
    log_file = f'{output_prefix}.log'
    logger = create_logger('BFBArchitect', log_file)
    if verbose:
        _add_stream_handler(logger)
    logger.info(f'Command: python {Path(__file__).resolve()} --graph {graph_fn} --output_prefix {output_prefix}' +
                 (' --multiple' if multiple else '') + (' --deletion' if deletion else '') + (' --whole_graph' if whole_graph else '') + (f' --region {region[0]}:{region[1]}-{region[2]}' if region else '') +
                 (f' --solver {solver}' if solver else ''))
    start_time = time.time()
    results = reconstruct_bfb_from_graph(
        graph_fn, centromere_dict=centromere_dict, solver=solver,
        multiple=multiple, whole_graph=whole_graph, region=region,
        verbose=verbose, log_file=log_file, threads=threads, min_lp_bound=min_lp_bound,
        max_graph_segments=max_graph_segments,
        deletion=deletion,
        reverse_polarity=reverse_polarity, max_time=max_time,
    )
    if not results:
        return
    for i, res in enumerate(results):
        region_prefix = output_prefix if (whole_graph or region is not None) else f'{output_prefix}_region{i + 1}'
        write_bfb_graph(f'{region_prefix}_BFB_graph.txt', res['new_segments'], res['svs'], res['sv_info'])
        write_bfb_cycles(f'{region_prefix}_BFB_cycles.txt', res['new_segments'], res['bfb_strings'], res['scores'], res['multiplicity'])
        logger.info(f'Generated {region_prefix}_BFB_graph.txt and {region_prefix}_BFB_cycles.txt')
        if plot:
            _plot_reconstruction(f'{region_prefix}_BFB', cnr_file=cnr_file, gene=gene,
                                 multiple=multiple, centromere_dict=centromere_dict)
    logger.info(f'Total time: {time.time() - start_time:.1f} seconds')

def _parse_region_string(region_str):
    """Parse 'chrN:start-end' into (chrom, int_start, int_end). Supports M/K suffixes."""
    def _parse_pos(s):
        s = s.strip()
        if s.upper().endswith('M'):
            return int(float(s[:-1]) * 1_000_000)
        if s.upper().endswith('K'):
            return int(float(s[:-1]) * 1_000)
        return int(s)
    chrom, rest = region_str.split(':')
    start_str, end_str = rest.split('-')
    return (chrom, _parse_pos(start_str), _parse_pos(end_str))


def _add_limit_options(parser):
    """Add the fit and time limits, shared with the batch entry point."""
    parser.add_argument("--min-lp-bound", type=float, default=_DEFAULT_LP_BOUND, dest='min_lp_bound',
                        help="Report no BFB sequence if the best possible fit (ILP objective) per copy exceeds "
                             "this value, with any solver. Multiple-candidate and read-path mode default to 25. "
                             "Use 0 or a negative value to disable this limit.")
    parser.add_argument("--max-time", type=float, default=DEFAULT_MAX_TIME, dest='max_time',
                        help=f"Time limit in seconds for each region's ILP (default: {DEFAULT_MAX_TIME}). A solve that "
                             "reaches it logs a warning and may differ between runs. "
                             "Use 0 or a negative value for no limit.")


def _normalize_limit_options(args):
    """Turn 0 and negative limits into None, which disables them."""
    if args.min_lp_bound is not _DEFAULT_LP_BOUND and args.min_lp_bound <= 0:
        args.min_lp_bound = None
    if args.max_time <= 0:
        args.max_time = None


def main():
    parser = argparse.ArgumentParser(description="BFBArchitect for detecting and reconstructing BFB sequences in an amplicon region.")
    parser.add_argument("--version", action="version", version=f"BFBArchitect {__version__}")
    parser.add_argument("--graph", help="Path to an AA-format _graph.txt file.", default=None)
    parser.add_argument("--whole_graph", help="Treat all segments as one region.", action='store_true')
    parser.add_argument("-g", "--gene", help="Gene annotation GTF file for visualization.", default=None)
    parser.add_argument("--bam", help="Path to a sorted bam file.", default=None)
    parser.add_argument("--cns", help="Path to a CNVkit .cns file (required in BAM mode).")
    parser.add_argument("--cnr", help="CNVkit .cnr file for coverage calibration in BAM mode and for plotting. "
                                      "A same-stem companion is detected for plotting only.")
    parser.add_argument("--no-plot", action="store_true", help="Skip PNG output.")
    parser.add_argument("--region", help="The amplified region (chr:start-end). For --graph: process this specific region only.", default=None)
    parser.add_argument("--segmentation", help="Consider CNV in segmentation", action='store_true')
    parser.add_argument("--path-constraints", action='store_true',
                        help="Use BAM read paths to break reconstruction ties (default: off).")
    parser.add_argument("--deletion", action="store_true",
                        help="Enable deletion correction (default: off).")
    parser.add_argument("--coverage", help="Sequencing coverage.", type=float, default=None)
    parser.add_argument("--no_expansion", help="Keep the specified region without expansion", action='store_true')
    parser.add_argument("--min_sv_cn", type=float, default=0.75, help="Minimum copy number for SV calling.")
    parser.add_argument("--min_mapq", type=int, default=20, help="Minimum mapping quality for SV calling.")
    parser.add_argument("--output_prefix", help="Prefix of output files.", required=True)
    parser.add_argument("--multiple", help="Reconstruct multiple BFB candidates", action='store_true')
    parser.add_argument("--reverse_polarity", help="Run the opposite of the computed BFB polarity.", action='store_true')
    parser.add_argument("--solver", help="ILP solver to use. Options: gurobi, mosek, and cbc (default: autodetect).", default=None)
    parser.add_argument("-t", "--threads", type=int, default=8, help="Number of threads for the ILP solver (default: 8).")
    parser.add_argument("--centromere", help="Path to a BED file of centromere regions.", default=None)
    parser.add_argument("--verbose", help="Print all log messages to stdout in addition to the log file.", action='store_true')
    _add_limit_options(parser)
    parser.add_argument("--max-graph-segments",
                        type=int, default=100, dest='max_graph_segments',
                        help="Maximum number of graph segments allowed per graph-mode region "
                             "(default: 100). Use 0 or a negative value "
                             "to disable this cutoff.")
    args = parser.parse_args()
    _normalize_limit_options(args)
    if args.max_graph_segments is not None and args.max_graph_segments <= 0:
        args.max_graph_segments = None
    try:
        cnr_file = _resolve_cnr_file(None if args.graph else args.cns, args.cnr)
    except FileNotFoundError as exc:
        parser.error(str(exc))
    centromere_dict = build_centromere_dict(args.centromere)
    if args.graph:
        if args.path_constraints:
            parser.error("--path-constraints requires BAM mode.")
        if args.whole_graph and args.region:
            parser.error("--whole_graph and --region are mutually exclusive.")
        parsed_region = _parse_region_string(args.region) if args.region else None
        run_bfb_from_graph(args.graph, args.output_prefix, args.multiple, args.solver,
                           args.whole_graph, region=parsed_region, gene=args.gene,
                           centromere_dict=centromere_dict, verbose=args.verbose, threads=args.threads,
                           min_lp_bound=args.min_lp_bound,
                           max_graph_segments=args.max_graph_segments,
                           deletion=args.deletion,
                           reverse_polarity=args.reverse_polarity,
                           cnr_file=cnr_file, plot=not args.no_plot, max_time=args.max_time)
    elif args.bam and args.cns and args.region:
        reconstruct_bfb_from_bam(
            args.bam, args.cns, args.region, args.output_prefix,
            segmentation=args.segmentation, deletion=args.deletion, coverage=args.coverage,
            multiple=args.multiple, no_expansion=args.no_expansion, min_sv_cn=args.min_sv_cn,
            min_mapq=args.min_mapq, solver=args.solver, centromere_dict=centromere_dict,
            verbose=args.verbose, threads=args.threads, min_lp_bound=args.min_lp_bound,
            reverse_polarity=args.reverse_polarity, use_read_paths=args.path_constraints, cnr_fn=args.cnr,
            max_time=args.max_time,
        )
        if not args.no_plot:
            _plot_reconstruction(args.output_prefix, cnr_file=cnr_file, gene=args.gene,
                                 multiple=args.multiple, centromere_dict=centromere_dict)
    else:
        parser.error("Provide either --graph or all of --bam, --cns, --region.")

if __name__ == "__main__":
    main()
