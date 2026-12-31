# guide-triage

[![tests](https://github.com/ewei7596/guide-triage/actions/workflows/tests.yml/badge.svg)](https://github.com/ewei7596/guide-triage/actions)

CRISPR guide design and off-target triage for **non-model *Drosophila* genomes**
(e.g. *D. miranda*, *D. pseudoobscura*), where web tools like CHOPCHOP often lack the genome.

It automates the manual workflow of: find SpCas9 (NGG) protospacers in a gene -> filter by GC,
homopolymers and self-complementarity -> check off-targets genome-wide -> map hits to the annotation
-> produce a ranked table ready for an IDT crRNA order.

## Status

- [x] Phase 2: load FASTA / GFF3, 1-based coordinate helpers, gene region, CDS exons in transcript order
- [x] Phase 3: find protospacers on both strands, cut site, which CDS exon is cut
- [x] Phase 4: GC, homopolymer and self-complementarity filters
- [ ] Phase 5A: own mismatch search on a small region
- [ ] Phase 5B: Cas-OFFinder integration (genome-wide, up to 4 mismatches)
- [ ] Phase 6: annotate off-targets (CDS? seed match?) and flag for manual review
- [ ] Phase 7: scoring + IDT-ready report
- [ ] Phase 8: validate against CRISPOR/CHOPCHOP on *D. melanogaster*, then run on lab species

## Install

```bash
conda env create -f environment.yml      # or: pip install -e ".[dev]"
conda activate guidetool
pytest -q
```

## Get data

```bash
conda install -c conda-forge ncbi-datasets-cli
scripts/download_data.sh GCF_000001215.4      # D. melanogaster (start here)
```

## Usage

```bash
guidetool --genome data/GCF_000001215.4/ncbi_dataset/data/GCF_000001215.4/*.fna \
          --gff    data/GCF_000001215.4/ncbi_dataset/data/GCF_000001215.4/genomic.gff \
          --gene w --flank 1000 --out white_guides.csv

See [examples/SPOT_CHECK.md](examples/SPOT_CHECK.md) for how to spot-check guides.
```

Output columns: `guide, pam, strand, start, end, cut_pos, cds_exon, gc, longest_run, selfcomp_kmers, pass_*`.
`cds_exon` = 1 means the cut is in the first coding exon (0 = not in CDS).

## Conventions

- All coordinates are **1-based inclusive** (GFF3 style); conversion to Python slicing lives only in `genome.genome_slice`.
- `cut_pos`: Cas9 cuts between `cut_pos` and `cut_pos + 1` on the forward strand (3 bp from the PAM).
- The PAM is never part of the guide sequence you order.

## Limitations

SpCas9 NGG only; no on-target efficiency model yet; self-complementarity is a k-mer heuristic, not RNA folding.

## Layout

```
guidetool/   genome.py  candidates.py  filters.py  cli.py
tests/       pytest suite
scripts/     data download
```
