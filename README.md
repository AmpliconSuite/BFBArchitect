# BFBArchitect

BFBArchitect is a tool for detecting and reconstructing breakage-fusion-bridge (BFB) cycles from
long-read sequencing (currently support Oxford Nanopore). 

## Dependencies

BFBArchitect requires Python>=3.8. Runtime dependencies are installed during the conda or pip installation process and include CNVkit, pandas, PuLP, pysam, matplotlib, and gurobipy.

## Installation
BFBArchitect can be installed and run on most modern Unix-like operating systems (e.g. Ubuntu 18.04+, CentOS 7+, macOS).

### Install from PyPI

```bash
python3 -m venv BFBArchitect_venv
source BFBArchitect_venv/bin/activate
pip install BFBArchitect
```

### Install from a local GitHub clone

For development, or for systems that cannot install BFBArchitect from PyPI, install it directly from a local clone:
```
git clone git@github.com:AmpliconSuite/BFBArchitect.git
cd BFBArchitect
```

If you can use conda, this is the recommended source-install route:
```bash
conda env create -f environment.yml
conda activate bfbarchitect
pip install -e . --no-deps
```

The `--no-deps` flag is intentional: it installs BFBArchitect from the local checkout and does not ask pip to resolve BFBArchitect dependencies from PyPI. The conda environment supplies the runtime dependencies.

If you cannot use PyPI at all, install the dependencies through conda, system packages, or locally downloaded wheels first, then install BFBArchitect with:
```bash
pip install -e . --no-deps
```

If you prefer a Python virtual environment and your machine can reach a package index for dependencies:
```bash
python3 -m venv BFBArchitect_venv
source BFBArchitect_venv/bin/activate
pip install -e .
```

Developers who plan to run tests should install the editable development extra instead:
```bash
pip install -e ".[dev]"
python -m pytest
```

For a non-editable local install from the clone:
```bash
pip install . --no-deps
```

After installation, the BFBArchitect commands are available from any directory:
```bash
BFBArchitect.py --help
BFBArchitect-call-cnv --help
BFBArchitect-batch --help
```

### Solver licenses and automatic fallback
Download a Gurobi optimizer license ([free for academic use](https://support.gurobi.com/hc/en-us/articles/360040541251-How-do-I-obtain-a-free-academic-license)) and place the ```gurobi.lic``` file at ```$HOME/gurobi.lic```, or set `GRB_LICENSE_FILE` to its location. BFBArchitect installs the Gurobi Python bindings by default and uses Gurobi when it can successfully start a licensed environment.

MOSEK remains available as the second automatic choice. Its default license location is `$HOME/mosek/mosek.lic`; BFBArchitect also honors `MOSEKLM_LICENSE_FILE` when it contains a license-file path, a directory containing `mosek.lic`, a platform-separated search list, a token server (`@host` or `port@host`), or inline license configuration. License contents are never logged.

Automatic selection uses Gurobi, then MOSEK, then the open-source CBC solver (slower, no solution pool). If an automatically selected commercial solver later fails because its license, network, or remote service is unavailable, BFBArchitect logs the failure and retries the next available solver. The solver can also be set explicitly via `--solver gurobi|mosek|cbc`; explicit requests are strict and do not silently switch solvers.
   

### CBC reproducibility

CBC automatically selects a canonical sequence when several solutions tie on the primary ILP objective. It preserves that objective within numerical tolerance, then lexicographically minimizes each consecutive block's `(start segment, end segment, direction)` in time order. This makes the returned string and downstream score reproducible across CBC builds when all stages finish. Canonical selection does not minimize the downstream score.

The additional solves can take substantially longer and share the existing CBC time budget (900 seconds by default). If proof of optimality or the tie-break cannot finish, a warning is logged and the last feasible solution is returned without a reproducibility guarantee. If the CBC process aborts, the solve is retried with another random seed, up to three attempts. No additional CLI or Python argument is required. Gurobi and MOSEK behavior is unchanged.


## Running
Before running BFBArchitect, genome-wide copy number (CN) calls must be generated from the aligned long-read data by running the follow script:
```
BFBArchitect-call-cnv <input.bam> <output_dir> <threads>
```
This command uses the packaged hg38 CNVkit reference by default. To use a different reference, pass `--reference-cnn <reference.cnn>`.
This creates `[input].cns` (segment-level copy ratios, required in BAM mode) and
`[input].cnr` (bin-level copy ratios, optional for coverage estimation and plotting).

Then run BFBArchitect to reconstruct potential BFB sequences for any genomic region ```chrom:start-end``` with copy number amplification. (The amplicon region can be detected by standard pipelines like [CoRAL](https://github.com/AmpliconSuite/CoRAL).)

### Usage
```
BFBArchitect.py --bam <input.bam> --cns <input.cns> --region <chrom:start-end> --output_prefix <dir/output_prefix> [--cnr <input.cnr>] [--path-constraints] [--segmentation] [--no-deletion] [--coverage <sequencing coverage>]
```
BFBArchitect supports reconstructing BFB sequences at the whole-genome level, given CoRAL results at ```CoRAL_output_directory```: 
```
BFBArchitect-batch --directory <CoRAL_output_directory> --bam <input.bam> --cns <input.cns> --output_prefix <dir/output_prefix> [--cnr <input.cnr>] [--path-constraints] [--segmentation] [--no-deletion] [--coverage <sequencing coverage>]
```
BFBArchitect also supports reconstructing BFB sequences directly from an [AmpliconArchitect](https://github.com/AmpliconSuite/AmpliconArchitect) (or BFBArchitect) `_graph.txt` file, with no BAM or CNS file required. Three modes are supported:
```
# Auto-detect BFB candidate regions (default) — one output set per region
BFBArchitect.py --graph <AA_graph.txt> --output_prefix <dir/output_prefix>

# Process a specific region only — single output at <output_prefix>_BFB_*
BFBArchitect.py --graph <AA_graph.txt> --region chr7:120000000-125000000 --output_prefix <dir/output_prefix>

# Treat all segments as one region — single output at <output_prefix>_BFB_*
BFBArchitect.py --graph <AA_graph.txt> --whole_graph --output_prefix <dir/output_prefix>

# Disable deletion handling, if needed for a control run
BFBArchitect.py --graph <AA_graph.txt> --no-deletion --output_prefix <dir/output_prefix>

# Run the opposite of the computed BFB polarity
BFBArchitect.py --graph <AA_graph.txt> --reverse_polarity --output_prefix <dir/output_prefix>
```
`--region` and `--whole_graph` are mutually exclusive.

### Required arguments (BAM mode)
- --bam <.bam file>: Aligned long reads
- --cns <.cns file>: The .cns file from genome-wide copy number calling
- --region <string>: A string that represents the amplified genomic region (e.g. chr1:1-1000000)
- --output_prefix <string>: The directory and prefix for all output files

### Required arguments (graph mode)
- --graph <_graph.txt file>: An AA-format breakpoint graph file
- --output_prefix <string>: The directory and prefix for all output files

### Optional arguments (BAM mode)
- --segmentation: Consider copy number variation when segmenting the amplicon region.
- --path-constraints: Use BAM-derived read paths as soft tie-breaking evidence for single-region or batch reconstruction (off by default).
- --coverage <float>: Normal BAM depth. Overrides automatic estimation, including when a .cnr is available.

### Estimating normal coverage in BAM mode

Use the plain CNVkit `.cns` and matching `.cnr` from the same BAM and reference.
Pass `--cnr FILE` in BAM mode to opt into CNVkit calibration. BFBArchitect
selects near-neutral autosomal `.cns` segments whose
usable bins cover at least 90% of their span. Usable bins have positive depth
and CNVkit weight of at least 0.5. BFBArchitect measures depth from the BAM
over those bins, divides by the segment's CNVkit ratio (`2**log2`), and
takes a median weighted by sampled bases. Sampling is capped per segment and
chromosome, and the run log records the amount of evidence used.

The estimate is calibrated to CNVkit's relative scale. For an independently
known two-copy depth, supply `--coverage`. Without `--cnr`, or when the
calibration has too few usable bins, BFBArchitect uses the existing
`.cns`-and-BAM estimate. A same-stem `.cnr` discovered automatically is used
only for plotting. `--no-plot` skips the PNG and still allows explicit
`--cnr` calibration.

### Optional arguments (deletion handling)
- --no-deletion: Disable deletion handling. Deletion handling is enabled by default in both BAM and graph modes. In BAM mode, deletion-support evidence is added back into affected segment copy-number estimates. In graph mode, same-chromosome deletion-edge CN is added back to sequence segments skipped by those deletion edges before constructing the BFB CN vector.
- --deletion: Enable deletion handling explicitly. This is the default and is retained for compatibility with older commands.

### Optional arguments (both modes)
- --multiple: Reconstruct multiple optimal BFB candidate sequences. This requires Gurobi solution pools; with MOSEK or CBC, BFBArchitect warns and continues with single-solution reconstruction.
- --solver gurobi|mosek|cbc: ILP solver to use (default: autodetect)
- -t / --threads <int>: Number of threads for the ILP solver (default: 8)
- --region <string>: (graph mode) process a specific region only, bypassing auto-detection (e.g. chr7:120000000-125000000). Mutually exclusive with --whole_graph.
- --whole_graph: (graph mode only) treat all segments as a single region instead of auto-detecting BFB regions
- --max-graph-segments <int>: (graph mode only) maximum number of graph segments allowed per graph-mode region (default: 100; use 0 to disable)
- --cnr <.cnr file>: Use bin-level CNVkit data for plots and, in BAM mode, for normal-depth calibration. If omitted in BAM mode, the plot looks for a same-stem .cnr beside the .cns and falls back to graph copy numbers.
- --no-plot: Skip PNG output.
- -g / --gene <gtf_file>: Gene annotation for visualization.
- --centromere <.bed file>: Path to a BED file of centromere regions (≥3 tab-separated columns: chrom, start, end). Multiple rows per chromosome are merged to a single midpoint. Falls back to built-in hg38 defaults if omitted. Example centromere BED files are packaged with BFBArchitect under `bfbarchitect.resources`.

### Output
- graph.txt: A text file describing the segment and structural variant information of a breakpoint graph constructed from the amplicon region. 
- cycles.txt: A text file including the reconstructed BFB sequences. 
- reads.txt: A text file storing information of supporting reads for structural variants.
- `<output_prefix>_1.png`: A plot of the reconstructed sequence and copy-number profile. Graph mode includes `_BFB` in the prefix. Multiple candidates use numbered PNGs.

## Sample run
Please download the sample input from this [link](https://drive.google.com/file/d/1OVAKD8kiH3vK9e2hE6YecMIoAulS_oId/view?usp=sharing), 
which includes sample.sorted.bam, sample.sorted.cns, and sample.sorted.cnr (for visualization). Run the following command:
```
BFBArchitect.py --bam BFBArchitect_input/sample.sorted.bam --cns BFBArchitect_input/sample.sorted.cns --region chr7:120000000-125000000 --output_prefix sample --coverage 15.0
```
The following files will be output:
1. [sample_graph.txt](https://github.com/AmpliconSuite/BFBArchitect/blob/main/sample/sample_graph.txt)
   ```
    SequenceEdge: StartPosition, EndPosition, PredictedCN, AverageCoverage, Size, NumberOfLongReads
    sequence	chr7:120000001-	chr7:123649137+	1	15.953404599498457	3649137	11764
    sequence	chr7:123649138-	chr7:124186212+	10	84.07632453567938	537075	8843
    sequence	chr7:124186213-	chr7:124347510+	5	48.4874021996553	161298	1607
    sequence	chr7:124347511-	chr7:124740114+	3	31.59089311367179	392604	2494
    sequence	chr7:124740115-	chr7:124999999+	7	61.75353714142794	259885	3388
    BreakpointEdge: StartPosition->EndPosition, PredictedCN, NumberOfLongReads
    concordant	chr7:123649137+->chr7:123649138-	1	50
    concordant	chr7:124186212+->chr7:124186213-	5	66
    concordant	chr7:124347510+->chr7:124347511-	3	40
    concordant	chr7:124740114+->chr7:124740115-	3	46
    discordant	chr7:123649138-->chr7:123650665-	4	33
    discordant	chr7:124184685+->chr7:124186212+	2	14
    discordant	chr7:124346947+->chr7:124347510+	1	7
    discordant	chr7:124740115-->chr7:124740275-	2	17
    discordant	chr7:124807844+->chr7:124840986-	7	51
    discordant	chr7:124998462+->chr7:124999999+	4	29
   ```
2. [sample_cycles.txt](https://github.com/AmpliconSuite/BFBArchitect/blob/main/sample/sample_cycles.txt)
   ```
    Interval	1	chr7	120000001	124999999
    List of cycle segments
    Segment	1	chr7	120000001	123649137
    Segment	2	chr7	123649138	124186212
    Segment	3	chr7	124186213	124347510
    Segment	4	chr7	124347511	124740114
    Segment	5	chr7	124740115	124999999
    List of longest subpath constraints
    Path=1;Copy_count=1;Segments=1+,2+,3+,4+,5+,5-,5+,5-,5+,5-,4-,3-,2-,2+,2-,2+,3+,3-,2-,2+,2-,2+,3+,4+,5+,5-;Path_constraints_satisfied=;Score=0.30515965787039095;Multiplicity=1
   ```
3. [sample_reads.txt](https://github.com/AmpliconSuite/BFBArchitect/blob/main/sample/sample_reads.txt)
   ```
    SV	SV_type	TST	#Support_reads	Query_gaps	Support_reads
    ...
   ```

The command also creates `sample_1.png` and picks up `sample.sorted.cnr` next to `sample.sorted.cns`.
![Visualization generated by BFBArchitect](https://github.com/AmpliconSuite/BFBArchitect/blob/main/sample/sample_1.png)

## Library usage

BFBArchitect can be imported directly to reconstruct BFB sequences from Python without invoking the CLI.

### From a graph file

```python
from bfbarchitect import reconstruct_bfb_from_graph, write_bfb_graph, write_bfb_cycles, visualize_BFB
from bfbarchitect import build_centromere_dict

# hg38 defaults; supply a BED file for another assembly:
#   centromere_dict = build_centromere_dict('/path/to/centromere.bed')
centromere_dict = build_centromere_dict()

results = reconstruct_bfb_from_graph(
    'path/to/sample_graph.txt',
    centromere_dict=centromere_dict,
    deletion=True,  # Optional; default is True. Set False for a no-deletion control.
    threads=8,    # Optional: number of ILP solver threads (default: 8)
    reverse_polarity=False,  # Optional: run the opposite computed polarity.
    silent=True   # Optional: suppress terminal output/logs
)
# results is a list of dicts, one per detected BFB region

for r in results:
    chrom, start, end = r['region']
    prefix = f'{chrom}_{start}'
    print(f"Region {chrom}:{start}-{end}")
    
    # Optionally write output files and visualize:
    write_bfb_graph(f'{prefix}_graph.txt', r['new_segments'], r['svs'], r['sv_info'])
    write_bfb_cycles(f'{prefix}_cycles.txt', r['new_segments'],
                     r['bfb_strings'], r['scores'], r['multiplicity'])
    
    # Generate the visualization PDF/PNG
    visualize_BFB(
        cycle_file=f"{prefix}_cycles.txt",
        graph_file=f"{prefix}_graph.txt",
        cnr_file=None,  # or path to .cnr for scatter plot
        output_prefix=f"{prefix}_BFB"
    )
```

Each result dict contains:
| Key | Type | Description |
|---|---|---|
| `region` | `(chrom, start, end)` | Detected BFB candidate region coordinates |
| `new_segments` | `list[(chrom, start, end, cn_float, coverage, read_count)]` | Segmented amplicon |
| `bfb_strings` | `list[list[int]]` | Reconstructed BFB paths (segment indices) |
| `scores` | `list[float]` | Per-candidate score (lower is better) |
| `multiplicity` | `int` | ILP multiplicity factor |
| `reverse_polarity` | `bool` | Whether the opposite computed polarity was used |
| `svs` | `list[SV]` | Discordant SVs in the region |
| `sv_info` | `dict[SV, (float, int)]` | Per-SV predicted CN and read count |

### From pre-segmented data

```python
from bfbarchitect import reconstruct_bfb, write_bfb_graph, write_bfb_cycles, visualize_BFB
from bfbarchitect import build_centromere_dict

centromere_dict = build_centromere_dict()

# new_segments: list of (chrom, start, end, cn_float, coverage, read_count)
# cn, lf, rf:   per-segment integer vectors aligned to new_segments
chrom = new_segments[0][0]
BFB_strings, scores, multiplicity = reconstruct_bfb(
    new_segments, cn, lf, rf,
    centromere_dict.get(chrom, 0),
    threads=8,  # Optional: number of ILP solver threads (default: 8)
    reverse_polarity=True,  # Optional: run the opposite computed polarity
)

# Optionally write output files and visualize:
prefix = "my_sample"
write_bfb_graph(prefix + '_graph.txt', new_segments, SVs, sv_info)
write_bfb_cycles(prefix + '_cycles.txt', new_segments, BFB_strings, scores, multiplicity)
visualize_BFB(prefix + '_cycles.txt', prefix + '_graph.txt', None, prefix)
```

## Contact
BFBArchitect is developed and maintained by Bafna Lab at UC San Diego. Please raise an issue or reach out to chl221@ucsd.edu if you have any questions. 

## License
This project is is licensed under the BSD 3-Clause License - see the [LICENSE.txt](https://github.com/AmpliconSuite/BFBArchitect/blob/main/LICENSE) file for details

### Path constraints in BAM mode

Pass `--path-constraints` to `BFBArchitect.py` in BAM mode or to `BFBArchitect-batch` to
extract ordered paths through the **final BFB segments** from primary and
supplementary alignments and their `SA` tags. By default, BAM runs skip read-path
extraction. Python callers can enable it with `reconstruct_bfb_from_bam(..., use_read_paths=True)`.
Paths contain signed, one-based segment occurrences: for
example, `2+,2-,2+` retains all three visits to segment 2. A path and its reverse
complement represent the same evidence. Matching requires the full contiguous
path in a linear reconstruction; it never wraps around the ends.

The optimization has three priorities:

1. Minimize the existing CN/foldback ILP objective.
2. Among proven primary-optimal solutions, maximize the summed read support of
   satisfied paths. Conflicting paths are soft evidence; they cannot worsen the
   primary fit. A distinct path contributes its support once per reconstruction.
3. For CBC, apply the existing deterministic tie-break among equally supported
   solutions.

CBC, Gurobi and MOSEK support this secondary objective. All optimization passes
share the original solve time budget. If the primary optimum is not proved, the
read tie-break is skipped. If the read optimization runs out of time, a warning
is logged and the best available feasible incumbent is retained; optimal read
support and completed CBC canonicalization are then not guaranteed. With no
usable read paths, reconstruction follows the existing solver behavior.

The initial extractor is deliberately conservative: it requires at least three
segment occurrences, MAPQ at least `--min_mapq` (default 20), and at least 500
matched bases at each alignment endpoint (weak segment overhangs are trimmed). Successive alignment query intervals may
have at most 100 bases of gap or overlap. Low-quality alignments, matched bases
outside the modeled segments, or larger query discontinuities break a chain.
Secondary alignments are excluded. Matched CIGAR bases support segment visits;
deletions/skips alone do not. Duplicate BAM records and `SA` entries are
collapsed by their reference/query spans. Actual BAM records take priority over approximate `SA` CIGARs; each read name supports a distinct path at most once. A read can
support different paths if its chain is broken into multiple usable pieces, so
total path support is not necessarily a count of unique reads. Short segments
and imperfect alignments can therefore leave little usable path evidence.

The cycles file lists each constraint, its support and whether any reported
reconstruction satisfies it. Each `Path=` line records its own exact
`Path_constraints_satisfied`, `Read_path_support_satisfied`, and
`Read_path_support_total`. These fields are recomputed from the emitted signed
sequence. The existing `Score` calculation is unchanged; selected strings and
therefore their downstream scores can change within a primary ILP tie.
Visualization accepts the additional metadata. Graph-only reconstruction has
no BAM evidence and keeps its existing behavior.

For pre-segmented Python workflows, pass paths explicitly. Coordinates must be
those of the **final** segments; native BFB segment endpoints are inclusive.
Do not reuse paths after trimming or renumbering segments.

```python
from bfbarchitect import ReadPath, read_paths_from_bam, read_path_metrics, reconstruct_bfb

# Or obtain these from an indexed BAM and your final segment list:
# paths = read_paths_from_bam('reads.bam', segments, min_mapq=20,
#                             min_overlap=500, max_query_gap=100)
paths = [ReadPath((2, -2, 2), support=5)]
strings, scores, multiplicity = reconstruct_bfb(
    segments, cn, lf, rf, centromere_pos, solver='cbc', read_paths=paths)
for sequence in strings:
    print(read_path_metrics(sequence, paths))
# Supply the same paths to write_bfb_cycles(..., read_paths=paths) for reporting.
```
