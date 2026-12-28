"""Load genome FASTA and GFF3 annotation, and extract sequences by coordinate.

COORDINATE CONVENTION (read this twice):
  * Everything public in this package uses 1-based, inclusive coordinates,
    exactly like GFF3 and genome browsers.
  * Python strings are 0-based and half-open, so a feature spanning
    start..end (1-based inclusive) is seq[start - 1:end].
  * Only the helper `genome_slice` does that conversion. Use it everywhere.
"""
import gzip
from urllib.parse import unquote

import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq

GFF_COLUMNS = ["seqid", "source", "type", "start", "end", "score", "strand", "phase", "attributes"]


def _open_text(path):
    path = str(path)
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path, "rt")


def load_genome(fasta_path):
    """Return {sequence_name: UPPERCASE sequence string}.

    Genome FASTAs are often soft-masked (lowercase repeats), so we uppercase.
    The name is the first word of the header (e.g. NC_004354.4).
    """
    genome = {}
    with _open_text(fasta_path) as handle:
        for record in SeqIO.parse(handle, "fasta"):
            genome[record.id] = str(record.seq).upper()
    return genome


def revcomp(seq):
    return str(Seq(seq).reverse_complement())


def genome_slice(genome, seqid, start, end):
    """Forward-strand sequence for 1-based inclusive start..end."""
    if start < 1 or end < start or end > len(genome[seqid]):
        raise ValueError(f"Bad coordinates {seqid}:{start}-{end} (length {len(genome[seqid])})")
    return genome[seqid][start - 1:end]


def feature_sequence(genome, seqid, start, end, strand):
    """Sequence of a feature in its own orientation (reverse-complemented if '-')."""
    s = genome_slice(genome, seqid, start, end)
    return revcomp(s) if strand == "-" else s


def _parse_attributes(attr_string):
    out = {}
    for field in attr_string.strip().split(";"):
        if "=" in field:
            key, value = field.split("=", 1)
            out[key] = unquote(value)
    return out


def load_features(gff3_path):
    """Parse a GFF3 file into a DataFrame.

    Columns: GFF columns plus parsed attribute columns `id`, `parent`, `name`, `gene`.
    start/end are ints (1-based inclusive, as in the file).
    """
    rows = []
    with _open_text(gff3_path) as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) != 9:
                continue
            rows.append(parts)
    df = pd.DataFrame(rows, columns=GFF_COLUMNS)
    df["start"] = df["start"].astype(int)
    df["end"] = df["end"].astype(int)
    attrs = df["attributes"].map(_parse_attributes)
    attr_keys = {"id": "ID", "parent": "Parent", "name": "Name", "gene": "gene"}
    for col, key in attr_keys.items():
        df[col] = attrs.map(lambda a, k=key: a.get(k))
    return df


def _find_gene_rows(features, gene_name):
    genes = features[features["type"] == "gene"]
    mask = (genes["name"] == gene_name) | (genes["gene"] == gene_name) | (genes["id"] == gene_name)
    found = genes[mask]
    if found.empty:
        raise KeyError(f"Gene '{gene_name}' not found in annotation")
    return found


def get_gene_region(features, gene_name, flank=1000, genome=None):
    """Coordinates of a gene plus flanking sequence (1-based inclusive).

    Returns dict: seqid, start, end, strand (gene itself) and
    region_start, region_end (gene +/- flank, clipped to the chromosome).
    """
    g = _find_gene_rows(features, gene_name).iloc[0]
    region_start = max(1, g["start"] - flank)
    region_end = g["end"] + flank
    if genome is not None:
        region_end = min(region_end, len(genome[g["seqid"]]))
    return {
        "gene": gene_name,
        "gene_id": g["id"],
        "seqid": g["seqid"],
        "start": int(g["start"]),
        "end": int(g["end"]),
        "strand": g["strand"],
        "region_start": int(region_start),
        "region_end": int(region_end),
    }


def get_cds_exons(features, gene_name):
    """CDS rows for the gene's longest-coding transcript, in TRANSCRIPT order.

    Plus-strand genes: ascending coordinates. Minus-strand genes: descending,
    so row 0 is always the first coding exon (the 'early' exon you want).
    Adds a column `cds_exon` numbered 1, 2, 3... in transcript order.
    """
    gene = _find_gene_rows(features, gene_name).iloc[0]
    transcripts = features[features["parent"] == gene["id"]]
    best, best_len = None, -1
    for tid in transcripts["id"].dropna().unique():
        cds = features[(features["type"] == "CDS") & (features["parent"] == tid)]
        total = int((cds["end"] - cds["start"] + 1).sum())
        if total > best_len:
            best, best_len = cds, total
    if best is None or best.empty:
        raise KeyError(f"No CDS features found for gene '{gene_name}'")
    ascending = gene["strand"] == "+"
    best = best.sort_values("start", ascending=ascending).reset_index(drop=True)
    best["cds_exon"] = best.index + 1
    return best
