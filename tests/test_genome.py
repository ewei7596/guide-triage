import pytest

from guidetool.genome import (
    feature_sequence,
    genome_slice,
    get_cds_exons,
    get_gene_region,
    load_features,
    load_genome,
)

FASTA = ">chr1 test\nacgtacgtac\nGTACGTACGT\n"  # lowercase + wrapped on purpose

GFF = "\n".join(
    [
        "##gff-version 3",
        "chr1\tRefSeq\tgene\t3\t18\t.\t-\t.\tID=gene-demo;Name=demo;gene=demo",
        "chr1\tRefSeq\tmRNA\t3\t18\t.\t-\t.\tID=rna-1;Parent=gene-demo",
        "chr1\tRefSeq\tCDS\t3\t6\t.\t-\t0\tID=cds-1a;Parent=rna-1",
        "chr1\tRefSeq\tCDS\t10\t18\t.\t-\t0\tID=cds-1b;Parent=rna-1",
        "",
    ]
)


@pytest.fixture
def files(tmp_path):
    fa = tmp_path / "g.fna"
    gf = tmp_path / "g.gff"
    fa.write_text(FASTA)
    gf.write_text(GFF)
    return fa, gf


def test_load_genome_uppercases_and_joins_lines(files):
    g = load_genome(files[0])
    assert g == {"chr1": "ACGTACGTACGTACGTACGT"}


def test_genome_slice_is_one_based_inclusive(files):
    g = load_genome(files[0])
    assert genome_slice(g, "chr1", 1, 4) == "ACGT"
    assert genome_slice(g, "chr1", 3, 3) == "G"
    with pytest.raises(ValueError):
        genome_slice(g, "chr1", 0, 4)
    with pytest.raises(ValueError):
        genome_slice(g, "chr1", 18, 25)


def test_feature_sequence_reverse_complements_minus_strand(files):
    g = load_genome(files[0])
    assert feature_sequence(g, "chr1", 1, 4, "+") == "ACGT"
    assert feature_sequence(g, "chr1", 1, 3, "-") == "CGT"  # revcomp of ACG


def test_gene_region_with_flank_is_clipped(files):
    g = load_genome(files[0])
    f = load_features(files[1])
    r = get_gene_region(f, "demo", flank=100, genome=g)
    assert (r["start"], r["end"], r["strand"]) == (3, 18, "-")
    assert (r["region_start"], r["region_end"]) == (1, 20)


def test_cds_exons_in_transcript_order_for_minus_strand(files):
    f = load_features(files[1])
    cds = get_cds_exons(f, "demo")
    # minus strand: first coding exon is the one with the HIGHER coordinates
    assert list(cds["start"]) == [10, 3]
    assert list(cds["cds_exon"]) == [1, 2]


def test_unknown_gene_raises(files):
    f = load_features(files[1])
    with pytest.raises(KeyError):
        get_gene_region(f, "nope")
