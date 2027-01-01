import pandas as pd

from guidetool.cli import main


def test_cli_end_to_end(tmp_path):
    # Tiny plus-strand gene with one guide + NGG inside the first CDS exon.
    guide = "GACGTACGTTAGCCTAGCAT"
    seq = "ATATATATAT" * 5 + guide + "TGG" + "ATATATATAT" * 5
    fa = tmp_path / "g.fna"
    fa.write_text(">chrT\n" + seq + "\n")
    gff = tmp_path / "g.gff"
    n = len(seq)
    gff.write_text(
        "\n".join(
            [
                "##gff-version 3",
                f"chrT\tx\tgene\t1\t{n}\t.\t+\t.\tID=gene-t;Name=tgene",
                f"chrT\tx\tmRNA\t1\t{n}\t.\t+\t.\tID=rna-t;Parent=gene-t",
                f"chrT\tx\tCDS\t1\t{n}\t.\t+\t0\tID=cds-t;Parent=rna-t",
                "",
            ]
        )
    )
    out = tmp_path / "out.csv"
    main(["--genome", str(fa), "--gff", str(gff), "--gene", "tgene", "--flank", "0", "--out", str(out)])
    df = pd.read_csv(out)
    row = df[(df["guide"] == guide) & (df["strand"] == "+")]
    assert len(row) == 1
    assert int(row.iloc[0]["cds_exon"]) == 1
    assert "pass_all_filters" in df.columns


def test_cli_no_selfcomp_flag_changes_pass_count(tmp_path):
    guide = "GACGTACGTTAGCCTAGCAT"  # fails self-complementarity (ACGT appears twice)
    seq = "ATATATATAT" * 5 + guide + "TGG" + "ATATATATAT" * 5
    fa = tmp_path / "g.fna"
    fa.write_text(">chrT\n" + seq + "\n")
    n = len(seq)
    gff = tmp_path / "g.gff"
    gff.write_text(
        f"chrT\tx\tgene\t1\t{n}\t.\t+\t.\tID=gene-t;Name=tgene\n"
        f"chrT\tx\tmRNA\t1\t{n}\t.\t+\t.\tID=rna-t;Parent=gene-t\n"
        f"chrT\tx\tCDS\t1\t{n}\t.\t+\t0\tID=cds-t;Parent=rna-t\n"
    )
    base = ["--genome", str(fa), "--gff", str(gff), "--gene", "tgene", "--flank", "0"]
    main(base + ["--out", str(tmp_path / "a.csv")])
    main(base + ["--no-selfcomp", "--out", str(tmp_path / "b.csv")])
    a = pd.read_csv(tmp_path / "a.csv")
    b = pd.read_csv(tmp_path / "b.csv")
    row_a = a[(a["guide"] == guide) & (a["strand"] == "+")].iloc[0]
    row_b = b[(b["guide"] == guide) & (b["strand"] == "+")].iloc[0]
    assert not row_a["pass_all_filters"]
    assert row_b["pass_all_filters"]
