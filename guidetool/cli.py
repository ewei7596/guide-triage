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
    cands = apply_filters(cands)

    cands.to_csv(args.out, index=False)
    n_pass = int(cands["pass_all_filters"].sum())
    n_cds = int(((cands["cds_exon"] > 0) & cands["pass_all_filters"]).sum())
    print(f"{args.gene}: {len(cands)} candidates, {n_pass} pass filters, {n_cds} of those cut inside CDS")
    print(f"Wrote {args.out}")
