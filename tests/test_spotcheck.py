import random

import pandas as pd
import pytest

from guidetool.candidates import annotate_cut_exon, candidates_dataframe
from guidetool.filters import apply_filters
from guidetool.spotcheck import ncbi_efetch_url, select_guides, to_markdown, verify_all, verify_row


@pytest.fixture
def toy():
    random.seed(3)
    seq = "".join(random.choice("ACGT") for _ in range(4000))
    genome = {"chrT": seq}
    df = candidates_dataframe(seq, "chrT", 1)
    cds = pd.DataFrame({"start": [1], "end": [4000], "cds_exon": [1]})
    df = apply_filters(annotate_cut_exon(df, cds))
    return genome, df


def test_select_guides_counts_and_strands(toy):
    _, df = toy
    chosen = select_guides(df, n=5, min_minus=2, seed=1)
    assert len(chosen) == 5
    assert (chosen["strand"] == "-").sum() >= 2
    assert chosen["pass_all_filters"].all()
    assert chosen["cds_exon"].gt(0).all()


def test_select_guides_is_deterministic(toy):
    _, df = toy
    a = select_guides(df, seed=7)
    b = select_guides(df, seed=7)
    assert a["guide"].tolist() == b["guide"].tolist()


def test_select_guides_raises_when_no_minus_strand(toy):
    _, df = toy
    with pytest.raises(ValueError):
        select_guides(df[df["strand"] == "+"], n=5, min_minus=2)


def test_all_candidates_verify(toy):
    genome, df = toy
    checks = verify_all(genome, df.head(200))
    assert checks["auto_check"].all()


def test_verify_detects_shifted_coordinates(toy):
    genome, df = toy
    row = df[df["strand"] == "-"].iloc[0].copy()
    row["start"] += 1
    row["end"] += 1
    assert not verify_row(genome, row)["sequence_ok"]


def test_efetch_url_strand_flag():
    assert "strand=1" in ncbi_efetch_url("NC_1", 10, 32, "+")
    assert "strand=2" in ncbi_efetch_url("NC_1", 10, 32, "-")
    assert "seq_start=10" in ncbi_efetch_url("NC_1", 10, 32, "-")


def test_markdown_has_five_rows_and_checkbox(toy):
    genome, df = toy
    chosen = select_guides(df, seed=0)
    md = to_markdown(chosen, verify_all(genome, chosen))
    assert md.count("[ ]") == 5
    assert md.count("| pass |") == 5
