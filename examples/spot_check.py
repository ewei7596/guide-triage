"""Pick 5 guides for a gene, verify them automatically, and write a markdown table.

Example:
    python examples/spot_check.py --genome data/.../genomic.fna --gff data/.../genomic.gff \
        --gene w --out examples/white_spot_checks.md

Then check each row BY HAND (see README of this script's output) and tick the box.
"""
import argparse

from guidetool.candidates import annotate_cut_exon, candidates_dataframe
from guidetool.filters import apply_filters
from guidetool.genome import genome_slice, get_cds_exons, get_gene_region, load_features, load_genome
from guidetool.spotcheck import fetch_ncbi_site, select_guides, to_markdown, verify_all


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--genome", required=True)
    p.add_argument("--gff", required=True)
    p.add_argument("--gene", required=True)
    p.add_argument("--flank", type=int, default=1000)
    p.add_argument("--n", type=int, default=5)
    p.add_argument("--min-minus", type=int, default=2)
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--online", action="store_true", help="also compare against sequence fetched from NCBI")
    p.add_argument("--out", default="spot_checks.md")
    a = p.parse_args()

    genome = load_genome(a.genome)
    feats = load_features(a.gff)
    region = get_gene_region(feats, a.gene, a.flank, genome)
    seq = genome_slice(genome, region["seqid"], region["region_start"], region["region_end"])
    df = candidates_dataframe(seq, region["seqid"], region["region_start"])
    df = apply_filters(annotate_cut_exon(df, get_cds_exons(feats, a.gene)))

    chosen = select_guides(df, a.n, a.min_minus, a.seed)
    checks = verify_all(genome, chosen)

    online = None
    if a.online:
        online = []
        for _, r in chosen.iterrows():
            site = fetch_ncbi_site(r["seqid"], r["start"], r["end"], r["strand"])
            online.append(site == r["guide"] + r["pam"])

    table = to_markdown(chosen, checks, online)
    with open(a.out, "w") as f:
        f.write(f"# Spot-checked guides for `{a.gene}`\n\nSeed {a.seed}. Tick the last column after checking each by hand.\n\n{table}")
    print(table)
    print(f"Wrote {a.out}")
    if not checks["auto_check"].all():
        print("WARNING: at least one automatic check FAILED. You probably have a coordinate or strand bug.")


if __name__ == "__main__":
    main()
