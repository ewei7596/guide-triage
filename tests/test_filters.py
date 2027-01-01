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


def test_fail_reason_names_the_failed_filters():
    df = pd.DataFrame({"guide": ["ATGCTGACCTTAAGCCAGTA", "A" * 20]})
    out = apply_filters(df)
    assert out.loc[0, "fail_reason"] == ""
    reasons = out.loc[1, "fail_reason"].split(";")
    assert "gc" in reasons and "homopolymer" in reasons


def test_use_selfcomp_false_does_not_reject_for_selfcomp():
    bad = "GACGTACGTTAGCCTAGCAT"  # contains ACGT twice: fails self-complementarity at k=4
    df = pd.DataFrame({"guide": [bad]})
    strict = apply_filters(df)
    relaxed = apply_filters(df, use_selfcomp=False)
    assert not strict.loc[0, "pass_all_filters"]
    assert "selfcomp" in strict.loc[0, "fail_reason"]
    assert relaxed.loc[0, "pass_all_filters"]
    assert relaxed.loc[0, "selfcomp_kmers"] > 0  # still measured


def test_rnafold_filter_rejects_hairpin_and_keeps_unstructured():
    pytest = __import__("pytest")
    pytest.importorskip("RNA")
    from guidetool.filters import rnafold_filter

    hairpin = "GGGGGCCCCCAAAAGGGGGCCCCC"[:20]      # strong stem-loop
    ok_hp, mfe_hp = rnafold_filter(hairpin)
    assert not ok_hp and mfe_hp < -3.0
    ok_plain, mfe_plain = rnafold_filter("ATATATATATATATATATAT")
    assert ok_plain and mfe_plain >= -3.0


def test_apply_filters_with_rnafold_adds_columns_and_reason():
    pytest = __import__("pytest")
    pytest.importorskip("RNA")
    df = pd.DataFrame({"guide": ["ATGCTGACCTTAAGCCAGTA", "GGGGGCCCCCAAAAGGGGGC"]})
    out = apply_filters(df, use_rnafold=True, min_mfe=-3.0)
    assert {"mfe", "pass_rnafold"} <= set(out.columns)
    assert "rnafold" in out.loc[1, "fail_reason"]


def test_rnafold_columns_absent_by_default():
    out = apply_filters(pd.DataFrame({"guide": ["ATGCTGACCTTAAGCCAGTA"]}))
    assert "mfe" not in out.columns
