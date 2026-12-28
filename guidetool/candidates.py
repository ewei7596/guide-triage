"""Find SpCas9 protospacer + NGG PAM sites on both strands.

All coordinates are 1-based inclusive on the FORWARD strand, regardless of
which strand the guide targets.

For every hit:
  start..end  : footprint of protospacer + PAM (23 bp)
  cut_pos     : Cas9 cuts between cut_pos and cut_pos + 1 (forward coordinates).
                The cut is 3 bp from the PAM, i.e. between protospacer
                positions 17 and 18.
"""
import re

import pandas as pd

from .genome import revcomp

_PATTERN = re.compile(r"(?=([ACGT]{20})([ACGT]GG))")
PROTOSPACER_LEN = 20
PAM_LEN = 3
SITE_LEN = PROTOSPACER_LEN + PAM_LEN


def find_protospacers(seq, seqid="", region_start=1):
    """All 20-nt protospacers followed by NGG, on both strands.

    seq          : forward-strand sequence of the region
    region_start : 1-based genomic coordinate of seq[0]
    Returns a list of dicts.
    """
    seq = seq.upper()
    L = len(seq)
    hits = []
    for strand, s in (("+", seq), ("-", revcomp(seq))):
        for m in _PATTERN.finditer(s):
            i = m.start()
            if strand == "+":
                start = region_start + i
                end = start + SITE_LEN - 1
                cut_pos = region_start + i + 16
            else:
                start = region_start + L - i - SITE_LEN
                end = region_start + L - 1 - i
                cut_pos = region_start + L - i - 18
            hits.append(
                {
                    "seqid": seqid,
                    "guide": m.group(1),
                    "pam": m.group(2),
                    "strand": strand,
                    "start": start,
                    "end": end,
                    "cut_pos": cut_pos,
                }
            )
    return hits


def candidates_dataframe(seq, seqid="", region_start=1):
    cols = ["seqid", "guide", "pam", "strand", "start", "end", "cut_pos"]
    df = pd.DataFrame(find_protospacers(seq, seqid, region_start), columns=cols)
    return df.sort_values("cut_pos").reset_index(drop=True)


def annotate_cut_exon(candidates, cds):
    """Add `cds_exon`: the CDS exon (1 = first coding exon) containing the cut, else 0.

    `cds` is the DataFrame from genome.get_cds_exons.
    """
    def exon_for(cut_pos):
        for _, row in cds.iterrows():
            if row["start"] <= cut_pos and cut_pos + 1 <= row["end"]:
                return int(row["cds_exon"])
        return 0

    out = candidates.copy()
    out["cds_exon"] = out["cut_pos"].map(exon_for)
    return out
