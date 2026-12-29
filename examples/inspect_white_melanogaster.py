import glob
from Bio.Seq import Seq
from guidetool.genome import (
    load_genome, load_features, get_gene_region, get_cds_exons, feature_sequence,
)

# Find the files you downloaded (adjust the accession if you used a different one)
fna = glob.glob("data/GCF_000001215.4/**/*.fna", recursive=True)[0]
gff = glob.glob("data/GCF_000001215.4/**/*.gff", recursive=True)[0]

genome = load_genome(fna)
feats = load_features(gff)

region = get_gene_region(feats, "w", flank=1000, genome=genome)
print("Gene region:", region)

cds = get_cds_exons(feats, "w")   # rows are already in transcript order
print(cds[["seqid", "start", "end", "strand", "phase", "cds_exon"]])

# Sequence of each CDS exon, in the gene's own orientation
exon_seqs = [
    feature_sequence(genome, r["seqid"], r["start"], r["end"], r["strand"])
    for _, r in cds.iterrows()
]

# Check 1: first coding exon only (partial protein, since the exon ends mid-gene)
first = exon_seqs[0]
first = first[: len(first) - len(first) % 3]   # drop leftover bases so translate() doesn't warn
print("\nFirst exon protein:\n", Seq(first).translate())

# Check 2: all CDS exons joined, which gives the full protein
full = "".join(exon_seqs)
protein = Seq(full).translate(to_stop=True)
print("\nFull protein length:", len(protein))
print(protein)