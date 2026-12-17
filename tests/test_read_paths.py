import tempfile
import types
import unittest
from pathlib import Path
from unittest.mock import patch

import pulp
import pysam
import bfbarchitect.BFBArchitect as bfb
import bfbarchitect.BFBSolver as solver
import bfbarchitect.endpoint as endpoint
from bfbarchitect.BFBVisualizer import parse_scores
from bfbarchitect.read_paths import (
    ReadPath, normalize_read_paths, reverse_path, path_is_satisfied,
    read_path_metrics, read_paths_from_bam, _alignment, _project_alignment,
)


class ReadPathTests(unittest.TestCase):
    def test_exact_linear_oriented_occurrences(self):
        self.assertTrue(path_is_satisfied([1,2,-2,2], (2,-2,2)))
        self.assertTrue(path_is_satisfied([-2,2,-2,-1], (2,-2,2)))
        self.assertFalse(path_is_satisfied([1,2,-2], (-2,1,2)))  # no wrapping
        self.assertFalse(path_is_satisfied([2,-2], (2,-2,2)))
        self.assertFalse(path_is_satisfied([2,1,-2,2], (2,-2,2)))

    def test_aggregate_reverse_complement_and_count_once(self):
        paths = normalize_read_paths([ReadPath((2,-2,2),2), ReadPath((-2,2,-2),3)])
        self.assertEqual(paths, [ReadPath((-2,2,-2),5)])
        metrics = read_path_metrics([2,-2,2,-2,2], paths)
        self.assertEqual(metrics, dict(satisfied=[1], constraints=1, support_satisfied=5, support_total=5))

    def test_invalid_paths_fail_early(self):
        for path in [ReadPath(()), ReadPath((0,)), ReadPath((3,)), ReadPath((1,),0), ReadPath((1,),1.5)]:
            with self.subTest(path=path), self.assertRaises(ValueError):
                normalize_read_paths([path], 2)


class BamPathTests(unittest.TestCase):
    segments = [('chr1',1000,1999), ('chr1',2000,2999)]

    def make_bam(self, directory, specs, reference='chr1'):
        bam = Path(directory)/'reads.bam'
        header = dict(HD=dict(VN='1.6',SO='coordinate'), SQ=[dict(SN=reference,LN=10000)])
        with pysam.AlignmentFile(bam,'wb',header=header) as out:
            for name, start, flag, cigar, mapq, sa in sorted(specs, key=lambda x: x[1]):
                read = pysam.AlignedSegment(out.header)
                read.query_name = name
                read.reference_id, read.reference_start = 0, start
                read.flag, read.cigarstring, read.mapping_quality = flag, cigar, mapq
                if sa is not None:
                    read.set_tag('SA',sa)
                out.write(read)
        pysam.index(str(bam))
        return bam

    def test_spanning_repeats_reverse_reads_and_supplementary_dedup(self):
        forward = 'chr1,2001,-,1000S1000M1000S,60,0;chr1,2001,+,2000S1000M,60,0;'
        reverse = 'chr1,2001,+,1000S1000M1000S,60,0;chr1,2001,-,2000S1000M,60,0;'
        specs = [
            ('forward',2000,0,'1000M2000S',60,forward),
            ('forward',2000,2048,'2000S1000M',60,'chr1,2001,+,1000M2000S,60,0;chr1,2001,-,1000S1000M1000S,60,0;'),
            # On reverse strand, query order runs opposite to the CIGAR.
            ('reverse',2000,16,'1000M2000S',60,reverse),
        ]
        with tempfile.TemporaryDirectory() as tmp:
            paths = read_paths_from_bam(self.make_bam(tmp,specs),self.segments)
        self.assertEqual(paths, [ReadPath((-2,2,-2),2)])

    def test_hard_clipped_supplementary_and_soft_clipped_sa_are_one_visit(self):
        sa = 'chr1,2001,-,1000S1000M1000S,60,0;chr1,2001,+,2000S1000M,60,0;'
        specs = [
            ('hard_clipped',2000,0,'1000M2000S',60,sa),
            ('hard_clipped',2000,2064,'1000H1000M1000H',60,None),
        ]
        with tempfile.TemporaryDirectory() as tmp:
            self.assertEqual(read_paths_from_bam(self.make_bam(tmp,specs),self.segments),[ReadPath((-2,2,-2))])

    def test_sa_gap_simplification_does_not_duplicate_middle_mapping(self):
        sa = 'chr1,2001,-,1000S1000M1000S,60,0;chr1,2001,+,2000S1000M,60,0;'
        specs = [
            ('gap_cigar',2000,0,'1000M2000S',60,sa),
            ('gap_cigar',2000,2064,'1000H500M10I10D490M1000H',60,None),
        ]
        with tempfile.TemporaryDirectory() as tmp:
            self.assertEqual(read_paths_from_bam(self.make_bam(tmp,specs),self.segments),[ReadPath((-2,2,-2))])

    def test_full_bam_cigar_wins_over_simplified_sa_with_same_spans(self):
        segments=[('chr1',1000,1999),('chr1',3000,3999),('chr1',4000,4999)]
        # The earlier auxiliary record introduces an approximate SA CIGAR
        # crossing an unmodeled gap. The full primary record skips that gap.
        specs = [
            ('prefer_record',500,2048,'3000S1000M',5,'chr1,1001,+,2000M1000D1000M1000S,60,0;'),
            ('prefer_record',1000,0,'1000M1000D2000M1000S',60,None),
        ]
        with tempfile.TemporaryDirectory() as tmp:
            self.assertEqual(read_paths_from_bam(self.make_bam(tmp,specs),segments),[ReadPath((-3,-2,-1))])

    def test_actual_record_mapq_wins_over_sa_metadata(self):
        sa = 'chr1,2001,-,1000S1000M1000S,60,0;chr1,2001,+,2000S1000M,60,0;'
        specs = [
            ('actual_low_mapq',2000,0,'1000M2000S',60,sa),
            ('actual_low_mapq',2000,2064,'1000H1000M1000H',5,None),
        ]
        with tempfile.TemporaryDirectory() as tmp:
            self.assertEqual(read_paths_from_bam(self.make_bam(tmp,specs),self.segments),[])

    def test_filtering_never_bridges_untrusted_middle_alignment(self):
        good = 'chr1,2001,-,1000S1000M1000S,60,0;chr1,2001,+,2000S1000M,60,0;'
        specs = [
            ('low',2000,0,'1000M2000S',60,good.replace('1000S1000M1000S,60','1000S1000M1000S,5')),
            ('outside',2000,0,'1000M2000S',60,good.replace('2001,-','5001,-')),
            ('bad',2000,0,'1000M2000S',60,'invalid-SA;'),
            ('secondary',2000,256,'1000M2000S',60,good),
            ('gap',2000,0,'1000M2200S',60,'chr1,2001,-,1000S1000M1200S,60,0;chr1,2001,+,2200S1000M,60,0;'),
            ('overlap',2000,0,'1000M2000S',60,'chr1,2001,-,1200S1000M800S,60,0;chr1,2001,+,2000S1000M,60,0;'),
        ]
        with tempfile.TemporaryDirectory() as tmp:
            self.assertEqual(read_paths_from_bam(self.make_bam(tmp,specs),self.segments),[])

    def test_adjacent_segments_single_alignment_and_chr_alias(self):
        segments = [('chr1',1000,1999),('chr1',2000,2999),('chr1',3000,3999)]
        with tempfile.TemporaryDirectory() as tmp:
            bam = self.make_bam(tmp,[('spanning',1000,0,'3000M',60,None)],reference='1')
            self.assertEqual(read_paths_from_bam(bam,segments),[ReadPath((-3,-2,-1))])

    def test_endpoint_anchor_threshold_and_deletions_are_not_matches(self):
        segments = {'chr1':[(1000,2000,1),(2000,3000,2),(3000,4000,3)]}
        self.assertEqual(_project_alignment(_alignment('chr1',1000,'+','1000M1000D1000M',60),segments),[(1,1000),(3,1000)])
        with tempfile.TemporaryDirectory() as tmp:
            bam = self.make_bam(tmp,[('weak',1600,0,'1800M',60,None)])
            self.assertEqual(read_paths_from_bam(bam,[('chr1',1000,1999),('chr1',2000,2999),('chr1',3000,3999)]),[])

    def test_separate_mappings_of_same_visit_are_collapsed(self):
        segments = [('chr1',1000,1999),('chr1',2000,2999),('chr1',3000,3999)]
        specs = [('split',1000,0,'500M2500S',60,'chr1,1501,+,500S2500M,60,0;')]
        with tempfile.TemporaryDirectory() as tmp:
            self.assertEqual(read_paths_from_bam(self.make_bam(tmp,specs),segments),[ReadPath((-3,-2,-1))])

    def test_cigar_projection_crosses_boundaries_and_skips_unmodeled_gaps(self):
        segments={'chr1':[(1000,1100,1),(1100,1200,2),(1300,1400,3)]}
        cases=[
            (1050,'+','25M5I25M100M100D50M',[(1,50),(2,100),(3,50)]),
            (1050,'-','25M5I25M100M100D50M',[(-3,50),(-2,100),(-1,50)]),
            (1050,'+','150M',[(1,50),(2,100)]),
            (1050,'+','151M',None),
            (1200,'+','50D10M',None),
            (1200,'+','100D10M',[(3,10)]),
            (900,'+','110M',None),
        ]
        for start,strand,cigar,expected in cases:
            with self.subTest(start=start,strand=strand,cigar=cigar):
                self.assertEqual(_project_alignment(_alignment('chr1',start,strand,cigar,60),segments),expected)

    def test_overlapping_segments_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            bam = self.make_bam(tmp,[])
            with self.assertRaisesRegex(ValueError,'overlap'):
                read_paths_from_bam(bam,[('chr1',1000,2000),('chr1',2000,3000)])


class SolverReadPathTests(unittest.TestCase):
    cn, lf, rf = [2,3], [0,0], [0,1]
    short, long = [1,2,-2,2], [1,2,-2,-1,1,2]

    def solve(self, paths):
        return solver.reconstruct_BFB_cbc(self.cn,self.lf,self.rf,1,max_threads=1,max_time=30,read_paths=paths)

    def test_read_support_changes_a_primary_tie_and_preserves_legacy_score(self):
        baseline, objective = self.solve([])
        supported, supported_objective = self.solve([ReadPath((2,-2,2),5)])
        self.assertEqual(baseline,self.long)
        self.assertEqual(supported,self.short)
        self.assertEqual(objective,supported_objective)
        segments = [('chr1',1000,1999,3,0,0),('chr1',2000,2999,4,0,0)]
        strings,scores,mult = bfb.reconstruct_bfb(segments,self.cn,self.lf,self.rf,0,solver='cbc',silent=True,threads=1,read_paths=[ReadPath((2,-2,2),5)])
        self.assertEqual(strings,[self.short])
        self.assertEqual(scores,[4.0])  # Existing score; read support is separate.
        self.assertEqual(mult,1)

    def test_conflicting_paths_use_support_counts_softly(self):
        for paths, expected in [
            ([ReadPath((2,-2,2),5),ReadPath((-2,-1,1),2)],self.short),
            ([ReadPath((2,-2,2),2),ReadPath((-2,-1,1),5)],self.long),
            ([ReadPath((2,-2,2)),ReadPath((-2,-1,1))],self.long),
            ([ReadPath((1,1,1),1000)],self.long),
        ]:
            with self.subTest(paths=paths):
                string,objective = self.solve(paths)
                self.assertEqual(string,expected)
                self.assertAlmostEqual(objective,3)

    def test_support_cannot_worsen_primary_objective(self):
        # This impossible-at-the-optimum path must not buy a worse CN/FB fit.
        baseline,primary = solver.reconstruct_BFB_cbc([1,1],[0,0],[0,0],1,max_threads=1)
        string,value = solver.reconstruct_BFB_cbc([1,1],[0,0],[0,0],1,max_threads=1,read_paths=[ReadPath((1,2,-2),100000)])
        self.assertEqual(value,primary)
        self.assertEqual(string,baseline)
        self.assertFalse(path_is_satisfied(string,(1,2,-2)))

    def test_no_evidence_does_not_add_a_read_model(self):
        with patch.object(endpoint,'add_read_path_model') as build:
            self.solve([])
        build.assert_not_called()

    def test_all_time_limits_share_the_original_deadline(self):
        command = solver._cbc_command
        limits = []
        def record(seconds, threads):
            limits.append(seconds)
            return command(seconds,threads)
        with patch.object(solver,'_cbc_command',side_effect=record):
            self.solve([ReadPath((2,-2,2))])
        self.assertGreaterEqual(len(limits),3)
        self.assertEqual(limits[0],30)
        self.assertTrue(all(0 < b <= a for a,b in zip(limits,limits[1:])))

    def test_interrupted_secondary_preserves_primary_incumbent(self):
        original = endpoint._solve_once
        for failure in (pulp.PulpSolverError('simulated process failure'),
                        endpoint._EndpointResult([], None, False)):
            primary = []

            def interrupt(*args, **kwargs):
                if not primary:
                    result = original(*args, **kwargs)
                    primary.append(result)
                    return result
                if isinstance(failure, Exception):
                    raise failure
                return failure

            with self.subTest(failure=failure), \
                    patch.object(endpoint, '_solve_once', side_effect=interrupt), \
                    self.assertLogs('BFBArchitect', level='WARNING'):
                sequence, value = self.solve([ReadPath((2,-2,2))])
                self.assertEqual(sequence, solver._build_bfb_string(primary[0].candidates[0]))
                self.assertEqual(value, 3)

    def test_less_read_support_called_optimal_does_not_replace_a_better_sequence(self):
        original = endpoint._solve_once
        better, worse = ([(1,2,0,1),(b,2,1,2),(b,2,0,3)] for b in (2,1))
        for paths, first, second in (([ReadPath((2,-2,2),5)], better, worse), ([ReadPath((-2,-1,1),5)], worse, better)):
            calls = []

            def solve_once(*args, **kwargs):
                calls.append(1)
                if len(calls) > 2:
                    return original(*args, **kwargs)
                return endpoint._EndpointResult([first if len(calls) == 1 else second], 3.0 if len(calls) == 1 else 0.0, True)

            with self.subTest(paths=paths), patch.object(endpoint, '_solve_once', side_effect=solve_once), \
                    self.assertLogs('BFBArchitect', level='WARNING') as logs:
                sequence, value = self.solve(paths)
                self.assertEqual(sequence, solver._build_bfb_string(first))
                self.assertEqual(value, 3)
                self.assertEqual(len(calls), 2)
                self.assertIn('may differ between runs', logs.output[-1])

    def test_unproven_primary_skips_read_support(self):
        original = endpoint._solve_cbc
        def interrupted(model,*args):
            original(model,*args)
            return types.SimpleNamespace(has_solution=True,status=types.SimpleNamespace(name='TimeLimit'))
        with patch.object(endpoint,'_solve_cbc',side_effect=interrupted), patch.object(endpoint,'add_read_path_model') as build, self.assertLogs('BFBArchitect',level='WARNING'):
            sequence,value = self.solve([ReadPath((2,-2,2))])
        build.assert_not_called()
        self.assertTrue(solver.check_BFB_string(sequence))
        self.assertEqual(value,3)

    def test_reverse_polarity_transforms_evidence_in_the_solver_frame(self):
        segments = [('chr1',1000,1999,3,0,0),('chr1',2000,2999,4,0,0)]
        paths = [ReadPath((2,-2,2),5)]
        with patch.object(bfb,'_solve_bfb_ilp',return_value=([[1,2,-2,2]],3)) as solve:
            strings,_,_ = bfb.reconstruct_bfb(segments,self.cn,self.lf,self.rf,0,solver='cbc',silent=True,reverse_polarity=True,read_paths=paths)
        self.assertEqual(solve.call_args.kwargs['read_paths'],normalize_read_paths([ReadPath((-1,1,-1),5)]))
        self.assertEqual(strings,[[-2,-1,1,-1]])

    def test_exact_output_support_and_visualizer_compatibility(self):
        paths = [ReadPath((2,-2,2),5),ReadPath((-2,-1,1),2)]
        segments = [('chr1',1000,1999,3,0,0),('chr1',2000,2999,4,0,0)]
        with tempfile.TemporaryDirectory() as tmp:
            fn = Path(tmp)/'cycles.txt'
            bfb.write_bfb_cycles(fn,segments,[self.short],[4],1,read_paths=paths)
            text = fn.read_text()
            self.assertIn('Path constraint 1\t2-,1-,1+\tSupport=2\tUnsatisfied',text)
            self.assertIn('Path constraint 2\t2-,2+,2-\tSupport=5\tSatisfied',text)
            self.assertIn('Path_constraints_satisfied=2;',text)
            self.assertIn('Read_path_support_satisfied=5;Read_path_support_total=7',text)
            scores,n = parse_scores(fn)
        self.assertEqual(n,2)
        self.assertEqual(scores[0]['Final_score'],'4')


class BamPipelineTests(unittest.TestCase):
    segments = BamPathTests.segments
    make_bam = BamPathTests.make_bam
    # Exercise native BAM extraction -> real CBC -> cycles output. Only the
    # pre-existing SV/CN stages are fixed to make the primary tie reproducible.
    def test_native_pipeline_uses_read_paths_only_when_enabled(self):
        from bfbarchitect.datatypes import SV
        sa = 'chr1,2001,-,1000S1000M1000S,60,0;chr1,2001,+,2000S1000M,60,0;'
        sv = SV('chr1',2999,'+','chr1',2999,'+')
        with tempfile.TemporaryDirectory() as tmp:
            bam = self.make_bam(tmp,[('supported',2000,0,'1000M2000S',60,sa)])
            for enabled in (False, True):
                with self.subTest(read_paths=enabled):
                    output = str(Path(tmp) / ('enabled' if enabled else 'default'))
                    argv = ['BFBArchitect.py', '--bam', str(bam), '--cns', 'unused.cns',
                            '--region', 'chr1:1000-2999', '--output_prefix', output,
                            '--coverage', '10', '--no_expansion', '--solver', 'cbc', '-t', '1']
                    if enabled:
                        argv.append('--path-constraints')
                    with patch('sys.argv', argv), \
                            patch.object(bfb, 'build_centromere_dict', return_value={'chr1': 0}), \
                            patch.object(bfb, 'call_SVs', return_value={sv: 5}), \
                            patch.object(bfb, 'segment_region', return_value=(self.segments, [])), \
                            patch.object(bfb, 'get_coverage_and_rc', side_effect=[(15, 10), (20, 10)]), \
                            patch.object(bfb, 'read_paths_from_bam', wraps=read_paths_from_bam) as extract:
                        bfb.main()
                    text = Path(output + '_cycles.txt').read_text()
                    if enabled:
                        extract.assert_called_once()
                        self.assertIn('Segments=1+,2+,2-,2+;', text)
                        self.assertIn('Read_path_support_satisfied=1;Read_path_support_total=1', text)
                        self.assertIn('Score=4.0', text)
                    else:
                        extract.assert_not_called()
                        self.assertIn('Segments=1+,2+,2-,1-,1+,2+;', text)
                        self.assertNotIn('Read_path_support_total', text)


class CommercialSolverReadPathTests(unittest.TestCase):
    def check_solver(self, name):
        solve = getattr(solver, 'reconstruct_BFB_'+name)
        try:
            _, primary = solve([2,3],[0,0],[0,1],1,max_threads=1,max_time=30)
        except ImportError as exc:
            self.skipTest(str(exc))
        except Exception as exc:
            if 'license' in str(exc).lower() or 'licence' in str(exc).lower():
                self.skipTest(str(exc))
            raise
        for paths, expected in [
            ([ReadPath((2,-2,2),5),ReadPath((-2,-1,1),2)],[1,2,-2,2]),
            ([ReadPath((2,-2,2),2),ReadPath((-2,-1,1),5)],[1,2,-2,-1,1,2]),
        ]:
            strings,value = solve([2,3],[0,0],[0,1],1,max_threads=1,max_time=30,read_paths=paths)
            self.assertEqual(value,primary)
            self.assertEqual(strings,[expected])

    def test_gurobi_prefers_weighted_paths_at_same_primary_fit(self):
        self.check_solver('gurobi')

    def test_mosek_prefers_weighted_paths_at_same_primary_fit(self):
        self.check_solver('mosek')


class BreakpointAnchorTests(unittest.TestCase):
    segments = BamPathTests.segments
    make_bam = BamPathTests.make_bam
    def test_small_internal_breakpoint_overhang_does_not_invent_a_third_visit(self):
        # The reverse alignment spills 50 bp from segment 2 into segment 1.
        # Trimming just the complete read-path endpoints would retain the
        # spurious internal segment 1 and falsely report 2-,1-,2+.
        sa = 'chr1,1951,-,1000S1050M,60,0;'
        specs = [('jitter',2000,0,'1000S1000M50S',60,sa)]
        # Reverse CIGAR query coordinates: [0,1050); forward: [1000,2000).
        with tempfile.TemporaryDirectory() as tmp:
            self.assertEqual(read_paths_from_bam(self.make_bam(tmp,specs),self.segments),[])


class ReadPathModelTests(unittest.TestCase):
    def test_ilp_matches_direct_search_for_both_objective_directions(self):
        paths = [
            ReadPath((2, -2, 2), 1), ReadPath((1, 2, -2, -1, 1), 2),
            ReadPath((-2, 2, 3), 4), ReadPath((1, 3), 8), ReadPath((2,), 16),
            ReadPath((2, 3, -3), 32), ReadPath((2, 3, -3, -1, 1), 64),
        ]
        for schedule in (
            [(1, 2, 0, 1), (2, 2, 1, 2), (2, 2, 0, 3)],
            [(1, 3, 1, 1), (2, 3, 0, 2), (2, 3, 1, 3)],
            [(1, 2, 0, 1), (1, 2, 1, 2), (1, 2, 0, 3)],
            [(1, 1, 0, 1), (1, 1, 1, 2), (1, 1, 0, 3)],
            [(1, 3, 0, 1), (1, 3, 1, 2), (1, 3, 0, 3)],
        ):
            sequence = solver._build_bfb_string(schedule)
            expected = sum(path.support for path in paths if path_is_satisfied(sequence, path.segments))
            for direction in (-1, 1):
                with self.subTest(sequence=sequence, direction=direction):
                    model = pulp.LpProblem('fixed_path', pulp.LpMinimize)

                    def binary(name):
                        return solver._add_variable(model, name, cat='Binary')

                    starts, ends, orientation = {}, {}, {}
                    for left, right, strand, step in schedule:
                        orientation[step] = strand
                        for segment in (1, 2, 3):
                            starts[step, segment] = binary(f'start_{step}_{segment}')
                            ends[step, segment] = binary(f'end_{step}_{segment}')
                            model += starts[step, segment] == int(segment == left)
                            model += ends[step, segment] == int(segment == right)
                    support = pulp.lpSum(endpoint.add_read_path_model(
                        model, paths, starts, ends, orientation, binary))
                    model.setObjective(direction * support)
                    status = model.solve(solver._cbc_command(10, 1))
                    self.assertTrue(solver._cbc_is_optimal(model, status))
                    self.assertEqual(support.value(), expected)


class ReadTieBudgetTests(unittest.TestCase):
    def test_cbc_exhausted_primary_budget_skips_read_model(self):
        with patch.object(solver._time,'monotonic',side_effect=[0,31]), \
                patch.object(endpoint,'add_read_path_model') as build, \
                self.assertLogs('BFBArchitect',level='WARNING'):
            string,value = solver.reconstruct_BFB_cbc([2,3],[0,0],[0,1],1,max_threads=1,max_time=30,read_paths=[ReadPath((2,-2,2))])
        build.assert_not_called()
        self.assertEqual(value,3)
        self.assertTrue(solver.check_BFB_string(string))

    def test_read_tied_cbc_output_stays_canonical_across_seeds(self):
        command = solver._cbc_command
        paths = [ReadPath((2,-2,2)),ReadPath((-2,-1,1))]
        for seed,threads in [(1,1),(7,2),(42,1)]:
            def seeded(seconds,count):
                cmd=command(seconds,count)
                cmd.options=[f'RandomS {seed}',f'randomCbcSeed {seed}']
                return cmd
            with self.subTest(seed=seed,threads=threads), patch.object(solver,'_cbc_command',side_effect=seeded):
                string,value = solver.reconstruct_BFB_cbc([2,3],[0,0],[0,1],1,max_threads=threads,max_time=30,read_paths=paths)
            self.assertEqual(string,[1,2,-2,-1,1,2])
            self.assertEqual(value,3)

    def check_commercial_budget(self,name):
        solve = getattr(solver,'reconstruct_BFB_'+name)
        try:
            with patch.object(solver._time,'monotonic',side_effect=[0,31]), \
                    patch.object(endpoint,'add_read_path_model') as build:
                strings,value = solve([2,3],[0,0],[0,1],1,max_threads=1,max_time=30,read_paths=[ReadPath((2,-2,2))])
        except ImportError as exc:
            self.skipTest(str(exc))
        except Exception as exc:
            if 'license' in str(exc).lower() or 'licence' in str(exc).lower():
                self.skipTest(str(exc))
            raise
        build.assert_not_called()
        self.assertEqual(value,3)
        self.assertTrue(all(solver.check_BFB_string(s) for s in strings))
        if name == 'gurobi':
            # Prefer read support already present in the primary pool, even
            # without enough budget to run another optimization pass.
            self.assertEqual(strings,[[1,2,-2,2]])

    def test_gurobi_uses_best_primary_pool_support_when_budget_exhausted(self):
        self.check_commercial_budget('gurobi')

    def test_mosek_exhausted_primary_budget_skips_read_model(self):
        self.check_commercial_budget('mosek')
