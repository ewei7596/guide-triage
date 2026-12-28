from guidetool.filters import (
    apply_filters,
    gc_filter,
    homopolymer_filter,
    longest_homopolymer,
    self_complementarity,
)
import pandas as pd


def test_gc_filter_bounds():
    assert gc_filter("A" * 20)[0] is False
    assert gc_filter("G" * 20)[0] is False
    ok, gc = gc_filter("ACGT" * 5)
    assert ok and gc == 0.5


def test_homopolymer():
    assert longest_homopolymer("ACGTTTTACG") == 4
    assert homopolymer_filter("ACGTTTTACG")[0] is False
    assert homopolymer_filter("ACGTTTACGA")[0] is True  # run of 3 allowed by default
    assert homopolymer_filter("ACGTTTTACG", max_run=4)[0] is True


def test_self_complementarity():
    # GGCC...GGCC: kmer GGCC is its own reverse complement and appears twice.
    assert self_complementarity("GGCCATATATGGCC", k=4) >= 1
    assert self_complementarity("ACACACACACACACACACAC", k=4) == 0


def test_apply_filters_columns():
    df = pd.DataFrame({"guide": ["ATGCTGACCTTAAGCCAGTA", "A" * 20]})
    out = apply_filters(df)
    assert list(out["pass_all_filters"]) == [True, False]
    for col in ("gc", "pass_gc", "longest_run", "pass_homopolymer", "selfcomp_kmers", "pass_selfcomp"):
        assert col in out.columns
