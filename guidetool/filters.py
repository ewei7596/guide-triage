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


def apply_filters(df, gc_low=0.40, gc_high=0.70, max_homopolymer=3, k=4, max_selfcomp=0, use_selfcomp=True):
    """Add measured values and pass/fail columns for every filter."""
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
    out["pass_all_filters"] = out[list(checks.values())].all(axis=1)
    out["fail_reason"] = out.apply(lambda r: ";".join(name for name, col in checks.items() if not r[col]), axis=1)
    return out
