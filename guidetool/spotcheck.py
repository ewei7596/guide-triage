"""Pick guides for manual spot-checking and verify them independently.

The automatic check re-extracts each guide's footprint from the genome using the
reported coordinates and strand, and confirms the sequence, PAM and cut site.
It does NOT replace checking a few guides by hand in an independent viewer
(that is what the NCBI links are for), but it catches coordinate/strand bugs fast.
"""
import urllib.request

import pandas as pd

from .genome import feature_sequence, genome_slice, revcomp


def select_guides(df, n=5, min_minus=2, seed=0):
    """Choose n guides, at least `min_minus` on the minus strand.

    Prefers guides that pass all filters and cut inside a CDS exon; falls back to
    looser pools if there aren't enough. Deterministic for a given seed.
    Returns a DataFrame sorted by cut position.
    """
    pools = []
    if {"pass_all_filters", "cds_exon"}.issubset(df.columns):
        pools.append(df[df["pass_all_filters"] & (df["cds_exon"] > 0)])
    if "pass_all_filters" in df.columns:
        pools.append(df[df["pass_all_filters"]])
    pools.append(df)

    for pool in pools:
        minus = pool[pool["strand"] == "-"]
        plus = pool[pool["strand"] == "+"]
        if len(minus) >= min_minus and len(pool) >= n:
            chosen_minus = minus.sample(min_minus, random_state=seed)
            rest = pool.drop(chosen_minus.index)
            chosen_rest = rest.sample(n - min_minus, random_state=seed)
            return pd.concat([chosen_minus, chosen_rest]).sort_values("cut_pos").reset_index(drop=True)
    raise ValueError(
        f"Could not find {n} guides with at least {min_minus} on the minus strand; "
        f"have {len(df)} candidates ({int((df['strand'] == '-').sum())} minus)."
    )


def verify_row(genome, row):
    """Independent re-check of one candidate against the genome. Returns dict of bools."""
    site = feature_sequence(genome, row["seqid"], row["start"], row["end"], row["strand"])
    left = genome_slice(genome, row["seqid"], row["cut_pos"], row["cut_pos"])
    right = genome_slice(genome, row["seqid"], row["cut_pos"] + 1, row["cut_pos"] + 1)
    g = row["guide"]
    if row["strand"] == "+":
        cut_ok = left == g[16] and right == g[17]
    else:
        cut_ok = revcomp(left) == g[17] and revcomp(right) == g[16]
    return {
        "sequence_ok": site == g + row["pam"],
        "pam_ok": row["pam"][1:] == "GG",
        "cut_ok": cut_ok,
    }


def verify_all(genome, df):
    results = [verify_row(genome, r) for _, r in df.iterrows()]
    out = pd.DataFrame(results)
    out["auto_check"] = out.all(axis=1)
    return out


def ncbi_efetch_url(seqid, start, end, strand):
    """NCBI E-utilities URL returning the site as FASTA in the GUIDE's orientation.

    strand=1 is forward, strand=2 returns the reverse complement. Opening this in a
    browser gives you an independent copy of the sequence: it should equal guide+PAM.
    """
    s = 1 if strand == "+" else 2
    return (
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
        f"?db=nuccore&id={seqid}&seq_start={start}&seq_stop={end}&strand={s}&rettype=fasta&retmode=text"
    )


def fetch_ncbi_site(seqid, start, end, strand, timeout=20):
    """Download the site from NCBI (needs internet). Returns the uppercase sequence."""
    with urllib.request.urlopen(ncbi_efetch_url(seqid, start, end, strand), timeout=timeout) as r:
        lines = r.read().decode().strip().splitlines()
    return "".join(l.strip() for l in lines if not l.startswith(">")).upper()


def to_markdown(df, checks, online=None):
    """Markdown table with a blank 'checked by hand' column for you to tick."""
    header = (
        "| # | Guide (5'->3') | PAM | Strand | Footprint | Cut after | CDS exon | Auto check | NCBI | Hand-checked |\n"
        "|---|---|---|---|---|---|---|---|---|---|\n"
    )
    rows = []
    for i, (_, r) in enumerate(df.iterrows()):
        auto = "pass" if checks.loc[i, "auto_check"] else "FAIL"
        if online is not None:
            auto += " / NCBI " + ("match" if online[i] else "MISMATCH")
        url = ncbi_efetch_url(r["seqid"], r["start"], r["end"], r["strand"])
        exon = int(r["cds_exon"]) if "cds_exon" in r else "-"
        rows.append(
            f"| {i + 1} | `{r['guide']}` | {r['pam']} | {r['strand']} | "
            f"{r['seqid']}:{r['start']}-{r['end']} | {r['cut_pos']} | {exon} | {auto} | [link]({url}) | [ ] |"
        )
    return header + "\n".join(rows) + "\n"
