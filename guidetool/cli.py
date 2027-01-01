"""Command-line entry point.  Currently covers Phases 2-4 of the roadmap:
load genome + annotation, find candidate guides in a gene, annotate exon, filter.
Off-target search (Phase 5) is the next thing to add.
"""
import argparse

from .candidates import annotate_cut_exon, candidates_dataframe
from .filters import apply_filters
from .genome import genome_slice, get_cds_exons, get_gene_region, load_features, load_genome


def build_parser():
    p = argparse.ArgumentParser(prog="guidetool", description=__doc__)
    p.add_argument("--genome", required=True, help="genome FASTA (.fna, optionally .gz)")
    p.add_argument("--gff", required=True, help="GFF3 annotation (optionally .gz)")
    p.add_argument("--gene", required=True, help="gene name or ID, e.g. w")
    p.add_argument("--flank", type=int, default=1000, help="bp of flanking sequence (default 1000)")
    p.add_argument("--out", default="guides.csv", help="output CSV")
    p.add_argument("--gc-min", type=float, default=0.40, help="minimum GC fraction (default 0.40)")
    p.add_argument("--gc-max", type=float, default=0.70, help="maximum GC fraction (default 0.70)")
    p.add_argument("--max-homopolymer", type=int, default=3, help="longest allowed single-base run (default 3)")
    p.add_argument("--selfcomp-k", type=int, default=4, help="k-mer size for self-complementarity (default 4)")
    p.add_argument("--max-selfcomp", type=int, default=0, help="allowed self-complementary k-mers (default 0)")
    p.add_argument("--no-selfcomp", action="store_true", help="do not reject guides for self-complementarity")
    p.add_argument("--rnafold", action="store_true",
                   help="also reject guides that fold strongly on themselves (needs ViennaRNA)")
    p.add_argument("--min-mfe", type=float, default=-3.0,
                   help="with --rnafold: reject guides with free energy below this, kcal/mol (default -3.0)")
    return p


def main(argv=None):
    args = build_parser().parse_args(argv)
    genome = load_genome(args.genome)
    features = load_features(args.gff)

    region = get_gene_region(features, args.gene, args.flank, genome)
    seq = genome_slice(genome, region["seqid"], region["region_start"], region["region_end"])
    cands = candidates_dataframe(seq, region["seqid"], region["region_start"])

    cds = get_cds_exons(features, args.gene)
    cands = annotate_cut_exon(cands, cds)
    cands = apply_filters(
        cands,
        gc_low=args.gc_min,
        gc_high=args.gc_max,
        max_homopolymer=args.max_homopolymer,
        k=args.selfcomp_k,
        max_selfcomp=args.max_selfcomp,
        use_selfcomp=not args.no_selfcomp,
        use_rnafold=args.rnafold,
        min_mfe=args.min_mfe,
    )

    cands.to_csv(args.out, index=False)
    n_pass = int(cands["pass_all_filters"].sum())
    n_cds = int(((cands["cds_exon"] > 0) & cands["pass_all_filters"]).sum())
    print(f"{args.gene}: {len(cands)} candidates, {n_pass} pass filters, {n_cds} of those cut inside CDS")
    print("Rejected by filter:",
          {name: int((~cands[col]).sum()) for name, col in
           [("gc", "pass_gc"), ("homopolymer", "pass_homopolymer"), ("selfcomp", "pass_selfcomp"),
            ("rnafold", "pass_rnafold")] if col in cands.columns})
    print(f"Wrote {args.out}")
