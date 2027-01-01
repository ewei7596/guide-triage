"""Guide quality filters from the lab protocol (section 2).

Each filter returns (passed: bool, measured_value) so the report can show WHY a
guide failed. Thresholds are parameters, not magic numbers.
"""
import re

import pandas as pd

from .genome import revcomp


def gc_content(guide):
    return (guide.count("G") + guide.count("C")) / len(guide)


def gc_filter(guide, low=0.40, high=0.70):
    gc = gc_content(guide)
    return (low <= gc <= high), gc


def longest_homopolymer(guide):
    runs = re.findall(r"A+|C+|G+|T+", guide)
    return max(len(r) for r in runs)


def homopolymer_filter(guide, max_run=3):
    """Fail if any single-base run is longer than max_run (default: fails on 4+)."""
    longest = longest_homopolymer(guide)
    return longest <= max_run, longest


def self_complementarity(guide, k=4):
    """Number of k-mers whose reverse complement appears later, non-overlapping.

    Simple heuristic for hairpin potential. For real RNA folding use ViennaRNA
    (RNAfold); that is a good stretch goal.
    """
    count = 0
    for i in range(len(guide) - k + 1):
        rc = revcomp(guide[i:i + k])
        if guide.find(rc, i + k) != -1:
            count += 1
    return count


def self_comp_filter(guide, k=4, max_hits=0):
    n = self_complementarity(guide, k)
    return n <= max_hits, n


def rnafold_mfe(guide):
    """Minimum free energy (kcal/mol) of the guide folded ALONE, via ViennaRNA.

    More negative = more stable secondary structure = more likely to fold back on
    itself instead of loading into Cas9. Requires the optional ViennaRNA package:
        pip install ViennaRNA      (or: conda install -c bioconda viennarna)
    Note: this folds the 20-nt spacer only, not spacer + tracrRNA scaffold, so it is a
    simplification.
    """
    try:
        import RNA
    except ImportError as e:  # pragma: no cover
        raise ImportError(
            "The RNA-folding filter needs ViennaRNA. Install it with "
            "'pip install ViennaRNA' or 'conda install -c bioconda viennarna'."
        ) from e
    _structure, mfe = RNA.fold(guide.upper().replace("T", "U"))
    return float(mfe)


def rnafold_filter(guide, min_mfe=-3.0):
    """Pass if the folded guide is no more stable than min_mfe (default -3.0 kcal/mol).

    The default was chosen by calibration on random 20-mers (it rejects ~16% of them);
    it is a starting point, not a published cutoff. Tune it on guides that worked in your lab.
    """
    mfe = rnafold_mfe(guide)
    return mfe >= min_mfe, mfe


def apply_filters(df, gc_low=0.40, gc_high=0.70, max_homopolymer=3, k=4, max_selfcomp=0,
                  use_selfcomp=True, use_rnafold=False, min_mfe=-3.0):
    """Add measured values, pass/fail columns and a `fail_reason` column.

    use_selfcomp=False still records the self-complementarity measurement, but the
    guide is not rejected for it.
    use_rnafold=True adds `mfe` and `pass_rnafold` columns (needs ViennaRNA) and
    rejects guides whose folded guide is more stable than min_mfe.
    """
    out = df.copy()
    gc = out["guide"].map(lambda g: gc_filter(g, gc_low, gc_high))
    out["gc"] = gc.map(lambda t: round(t[1], 3))
    out["pass_gc"] = gc.map(lambda t: t[0])
    hp = out["guide"].map(lambda g: homopolymer_filter(g, max_homopolymer))
    out["longest_run"] = hp.map(lambda t: t[1])
    out["pass_homopolymer"] = hp.map(lambda t: t[0])
    sc = out["guide"].map(lambda g: self_comp_filter(g, k, max_selfcomp))
    out["selfcomp_kmers"] = sc.map(lambda t: t[1])
    out["pass_selfcomp"] = sc.map(lambda t: t[0])

    checks = {"gc": "pass_gc", "homopolymer": "pass_homopolymer"}
    if use_selfcomp:
        checks["selfcomp"] = "pass_selfcomp"
    if use_rnafold:
        fold = out["guide"].map(lambda g: rnafold_filter(g, min_mfe))
        out["mfe"] = fold.map(lambda t: round(t[1], 2))
        out["pass_rnafold"] = fold.map(lambda t: t[0])
        checks["rnafold"] = "pass_rnafold"
    out["pass_all_filters"] = out[list(checks.values())].all(axis=1)
    out["fail_reason"] = out.apply(
        lambda r: ";".join(name for name, col in checks.items() if not r[col]), axis=1
    )
    return out
