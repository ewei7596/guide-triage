import pandas as pd

from guidetool.candidates import annotate_cut_exon, find_protospacers
from guidetool.genome import revcomp

GUIDE = "GACGTACGTTAGCCTAGCAT"  # 20 nt
PAM = "TGG"
FLANK5 = "ATATATATATATATATATAT"
FLANK3 = "TATATATATATATATATATA"
PLUS_SEQ = FLANK5 + GUIDE + PAM + FLANK3


def footprint(seq, hit, region_start=1):
    """Re-extract the 23 bp footprint from forward coords and put it in guide orientation."""
    fwd = seq[hit["start"] - region_start: hit["end"] - region_start + 1]
    return revcomp(fwd) if hit["strand"] == "-" else fwd


def test_plus_strand_hit_found_with_correct_coordinates():
    hits = find_protospacers(PLUS_SEQ, "chrT", 1)
    h = [x for x in hits if x["guide"] == GUIDE and x["strand"] == "+"]
    assert len(h) == 1
    h = h[0]
    assert h["pam"] == PAM
    assert h["start"] == len(FLANK5) + 1
    assert h["end"] == h["start"] + 22


def test_cut_site_is_between_protospacer_positions_17_and_18():
    h = [x for x in find_protospacers(PLUS_SEQ) if x["guide"] == GUIDE and x["strand"] == "+"][0]
    left_base = PLUS_SEQ[h["cut_pos"] - 1]  # base at cut_pos (1-based)
    right_base = PLUS_SEQ[h["cut_pos"]]     # base at cut_pos + 1
    assert left_base == GUIDE[16]
    assert right_base == GUIDE[17]


def test_minus_strand_hit_is_found_and_maps_back_correctly():
    minus_seq = revcomp(PLUS_SEQ)
    h = [x for x in find_protospacers(minus_seq) if x["guide"] == GUIDE and x["strand"] == "-"]
    assert len(h) == 1
    h = h[0]
    assert footprint(minus_seq, h) == GUIDE + PAM
    # On the minus strand the cut still sits between guide positions 17 and 18:
    # in forward coordinates the base at cut_pos is guide[17] and cut_pos+1 is guide[16].
    assert revcomp(minus_seq[h["cut_pos"] - 1]) == GUIDE[17]
    assert revcomp(minus_seq[h["cut_pos"]]) == GUIDE[16]


def test_every_hit_footprint_matches_guide_and_pam_on_random_sequence():
    import random
    random.seed(0)
    seq = "".join(random.choice("ACGT") for _ in range(3000))
    hits = find_protospacers(seq, region_start=5000)
    assert len(hits) > 50  # NGG is common, so plenty of sites
    for h in hits:
        assert footprint(seq, h, region_start=5000) == h["guide"] + h["pam"]
        assert h["pam"].endswith("GG")


def test_region_start_offsets_coordinates():
    a = find_protospacers(PLUS_SEQ, region_start=1)
    b = find_protospacers(PLUS_SEQ, region_start=1001)
    assert [x["start"] + 1000 for x in a] == [x["start"] for x in b]


def test_annotate_cut_exon():
    cands = pd.DataFrame({"cut_pos": [105, 250, 500]})
    cds = pd.DataFrame({"start": [100, 200], "end": [150, 300], "cds_exon": [1, 2]})
    out = annotate_cut_exon(cands, cds)
    assert list(out["cds_exon"]) == [1, 2, 0]
