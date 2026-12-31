# Spot-checking guides

This walks through verifying a handful of candidate guides by hand, so coordinate and
strand bugs are caught before anything else is built on top of them.

## 1. Find your genome and annotation files

```bash
find data -name "*.fna" -o -name "*.gff"
```

## 2. Generate the spot-check table

Use the real file names from step 1 (not the placeholders):

```bash
python examples/spot_check.py --genome <path/to/.fna> --gff <path/to/.gff> --gene w --out examples/white_spot_checks.md
```

This picks 5 guides (at least 2 on the minus strand, preferring guides that pass the
filters and cut inside a coding exon), re-checks each against the genome automatically,
and writes a markdown table. The same `--seed` always picks the same guides.

Useful options:

| Option | Meaning |
|---|---|
| `--n 5` | number of guides |
| `--min-minus 2` | minimum number on the minus strand |
| `--seed 0` | change to get a different set |
| `--online` | also compare each guide against the sequence fetched from NCBI |

If the script prints `WARNING: at least one automatic check FAILED`, there is a
coordinate or strand bug. Fix it and add a test before continuing.

## 3. Check each guide by hand

The automatic check uses the same genome file as the tool, so it cannot catch a problem
with the data itself. For each row:

1. Open the NCBI link. It returns the site as FASTA in the guide's orientation.
2. Confirm the sequence equals the guide followed by its PAM.
3. Confirm the PAM ends in `GG` and the strand matches the table.
4. If everything matches, change `[ ]` to `[x]` in the *Hand-checked* column.

Only tick a box for a guide you have actually compared.

## 4. Commit

```bash
pytest -q
git add -A
git commit -m "Add verified white guide spot-checks"
git push
```
