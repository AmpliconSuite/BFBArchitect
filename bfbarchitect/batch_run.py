"""Console entry point for batch BFBArchitect runs over CoRAL graph outputs."""

from __future__ import annotations

import argparse
import os

if __package__:
    from bfbarchitect.datatypes import SV, chrom_sort_key, build_centromere_dict
    from bfbarchitect.BFBArchitect import reconstruct_bfb_from_bam, _resolve_cnr_file, _plot_reconstruction
else:  # run directly as a script from a source checkout
    from datatypes import SV, chrom_sort_key, build_centromere_dict
    from BFBArchitect import reconstruct_bfb_from_bam, _resolve_cnr_file, _plot_reconstruction

def parse_SV(sv_str):
    bkp1, bkp2 = sv_str.split("->")
    chr1, pos1_dir1 = bkp1.split(":")
    pos1, dir1 = pos1_dir1[:-1], pos1_dir1[-1]
    chr2, pos2_dir2 = bkp2.split(":")
    pos2, dir2 = pos2_dir2[:-1], pos2_dir2[-1]
    return SV(chr1, int(pos1), dir1, chr2, int(pos2), dir2)


def find_foldbacks(directory):
    foldbacks = []
    for root, dirs, files in os.walk(directory):
        for file in files:
            if file.endswith("graph.txt"):
                filepath = os.path.join(root, file)
                with open(filepath, "r") as f:
                    for line in f:
                        if line.startswith("discordant"):
                            sv_str = line.split()[1]
                            sv = parse_SV(sv_str)
                            if sv.is_foldback():
                                foldbacks.append(sv)
    return foldbacks


def cluster_foldbacks(foldbacks, distance_threshold=5000000):
    clusters = []
    unclustered_foldbacks = foldbacks.copy()
    current_cluster = []
    while unclustered_foldbacks:
        if current_cluster:
            current_sv = current_cluster[-1]
        else:
            current_sv = unclustered_foldbacks.pop(0)
            current_cluster.append(current_sv)

        closest_sv = None
        closest_distance = float("inf")
        for sv in unclustered_foldbacks:
            if sv.chrom1 == current_sv.chrom1:
                distance = abs(sv.bp1 - current_sv.bp1)
                if distance < closest_distance:
                    closest_distance = distance
                    closest_sv = sv
        if closest_sv and closest_distance <= distance_threshold:
            unclustered_foldbacks.remove(closest_sv)
            current_cluster.append(closest_sv)
        else:
            current_cluster.sort(key=lambda sv: (chrom_sort_key(sv.chrom1), sv.bp1))
            clusters.append(current_cluster)
            current_cluster = []
    if current_cluster:
        current_cluster.sort(key=lambda sv: (chrom_sort_key(sv.chrom1), sv.bp1))
        clusters.append(current_cluster)
    clusters.sort(key=lambda cluster: (chrom_sort_key(cluster[0].chrom1), cluster[0].bp1))
    return clusters


def build_parser():
    parser = argparse.ArgumentParser(
        description="Run BFBArchitect based on CoRAL outputs at whole-genome level."
    )
    parser.add_argument("--directory", help="Directory containing CoRAL graph files", required=True)
    parser.add_argument("--bam", help="Path to a sorted BAM file", required=True)
    parser.add_argument("--cns", help="Path to a CNVkit .cns file", required=True)
    parser.add_argument("--cnr", help="CNVkit .cnr file for coverage calibration in BAM mode and for plotting. "
                                      "A same-stem companion is detected for plotting only.")
    parser.add_argument("--no-plot", action="store_true", help="Skip PNG output.")
    parser.add_argument("--output_prefix", help="Prefix of output files.", required=True)
    parser.add_argument("--segmentation", help="Consider CNV in segmentation", action="store_true")
    parser.add_argument("--path-constraints", action="store_true",
                        help="Use BAM read paths to break reconstruction ties (default: off).")
    deletion_options = parser.add_mutually_exclusive_group()
    deletion_options.add_argument("--deletion", action="store_true",
                                  help="Enable deletion correction (default: off).")
    deletion_options.add_argument("--no-deletion", dest="deletion", action="store_false",
                                  help="Disable deletion correction (the default).")
    parser.set_defaults(deletion=False)
    parser.add_argument("--coverage", help="Sequencing coverage (if provided, estimation from cns will be skipped)",
                        type=float, default=None)
    parser.add_argument("--multiple", help="Reconstruct multiple BFB candidates", action="store_true")
    parser.add_argument("--no_expansion", help="Keep the specified region without expansion", action="store_true")
    parser.add_argument("--min_sv_cn", type=float, default=0.75,
                        help="Minimum copy number for SV calling (default: 0.75)")
    parser.add_argument("--min_mapq", type=int, default=20,
                        help="Minimum mapping quality for SV calling (default: 20)")
    parser.add_argument("--solver", help="ILP solver to use: gurobi, mosek, or cbc (default: autodetect)",
                        default=None)
    parser.add_argument("--gene", help="Gene annotation", default=None)
    parser.add_argument("--centromere", help="Path to a centromere BED file (hg38 defaults used if not provided).",
                        default=None)
    parser.add_argument("-t", "--threads", type=int, default=8,
                        help="Number of threads for the ILP solver (default: 8).")
    return parser


def main():
    parser = build_parser()
    args = parser.parse_args()
    try:
        cnr_file = _resolve_cnr_file(args.cns, args.cnr)
    except FileNotFoundError as exc:
        parser.error(str(exc))
    centromere_dict = build_centromere_dict(args.centromere)
    foldbacks = find_foldbacks(args.directory)
    foldback_clusters = cluster_foldbacks(foldbacks)
    for i, cluster in enumerate(foldback_clusters):
        print(f"Cluster {i + 1}:")
        for sv in cluster:
            print(f"  {sv}")
    for i, cluster in enumerate(foldback_clusters):
        chrom = cluster[0].chrom1
        start = cluster[0].bp1
        end = cluster[-1].bp1 if len(cluster) > 1 else cluster[0].bp2
        region_str = f"{chrom}:{start}-{end}"
        output_prefix = f"{args.output_prefix}_amplicon{i + 1}"
        print(f"Cluster {i + 1}: amplified region {region_str}")
        reconstruct_bfb_from_bam(
            bam_fn=args.bam,
            cns_fn=args.cns,
            region=region_str,
            output_prefix=output_prefix,
            segmentation=args.segmentation,
            deletion=args.deletion,
            coverage=args.coverage,
            multiple=args.multiple,
            no_expansion=args.no_expansion,
            min_sv_cn=args.min_sv_cn,
            min_mapq=args.min_mapq,
            solver=args.solver,
            centromere_dict=centromere_dict,
            threads=args.threads,
            use_read_paths=args.path_constraints,
            cnr_fn=args.cnr,
        )
        if not args.no_plot:
            _plot_reconstruction(output_prefix, cnr_file=cnr_file, gene=args.gene,
                                 multiple=args.multiple, centromere_dict=centromere_dict)



if __name__ == "__main__":
    main()
