# Example outputs

Generated with guide-triage on *D. melanogaster* (assembly GCF_000001215.4), gene `w` (white), 1,000 bp flank.

| File | Command |
|---|---|
| `white_default.csv` | `guidetool --genome data/GCF_000001215.4/ncbi_dataset/data/GCF_000001215.4/GCF_000001215.4_Release_6_plus_ISO1_MT_genomic.fna --gff data/GCF_000001215.4/ncbi_dataset/data/GCF_000001215.4/genomic.gff --gene w --out white_default.csv` |
| `white_no_selfcomp.csv` | same, plus `--no-selfcomp` |
| `white_k5.csv` | same, plus `--selfcomp-k 5` |
| `white_rnafold.csv` | same, plus `--rnafold` (default `--min-mfe -3.0`) |

Columns: guide, pam, strand, start, end, cut_pos (Cas9 cuts between cut_pos and cut_pos+1),
cds_exon (1 = first coding exon, 0 = not in CDS), gc, longest_run, selfcomp_kmers,
pass_* (filter results), pass_all_filters, fail_reason.

With `--rnafold`: mfe (folding free energy of the guide alone, kcal/mol; more negative = more stable structure),
pass_rnafold. The folding filter folds the 20-nt spacer only, not spacer plus tracrRNA scaffold.

Coordinates are 1-based inclusive. Off-target search is not included yet.

Example pass rates for White in D. melanogaster: default 366/837, '--no-selfcomp' 487/837, '--selfcomp-k 5' 447/837, '--rnafold' 315/837.
