"""End-to-end CLI test on the bundled example annotation."""

import csv
from pathlib import Path

from musabid.cli import main

EXAMPLE = Path(__file__).resolve().parents[1] / "examples" / "mini.gff3"


def test_find_end_to_end(tmp_path, capsys):
    out = tmp_path / "out"
    rc = main(["find", "-g", str(EXAMPLE), "-o", str(out)])
    assert rc == 0

    pairs_path = out / "pairs.tsv"
    assert pairs_path.exists()
    with open(pairs_path, newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    labels = {r["left_id"] + "--" + r["right_id"] for r in rows}
    # gC--gD is blocked by an ncRNA in its intergenic region -> excluded
    assert labels == {"gA--gB", "gG--gH"}

    excluded = out / "excluded.tsv"
    with open(excluded, newline="", encoding="utf-8") as fh:
        excl = list(csv.DictReader(fh, delimiter="\t"))
    assert len(excl) == 1
    assert excl[0]["left_id"] == "gC"
    assert "ncRNA" in excl[0]["excluded_reason"]

    bed = (out / "promoters.bed").read_text(encoding="utf-8").splitlines()
    assert len(bed) == 2
    # gA(-): TSS at 2000; gB(+): TSS at 2500 -> region [2000, 2500] = BED 1999..2500
    assert bed[0].startswith("chr1\t1999\t2500\tgA--gB")

    summary = (out / "run_summary.txt").read_text(encoding="utf-8")
    assert "kept=2" in summary
    assert "blocked_excluded=1" in summary

    captured = capsys.readouterr().out
    assert "kept              : 2" in captured


def test_soft_block_keeps_pair(tmp_path):
    out = tmp_path / "out_soft"
    main(["find", "-g", str(EXAMPLE), "-o", str(out), "--soft-block"])
    with open(out / "pairs.tsv", newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    labels = {r["left_id"] for r in rows}
    assert {"gA", "gC", "gG"} <= labels
    gC = [r for r in rows if r["left_id"] == "gC"][0]
    assert gC["blocked_types"] == "ncRNA"


def test_biotype_filter(tmp_path):
    out = tmp_path / "out_bio"
    main(["find", "-g", str(EXAMPLE), "-o", str(out), "--biotype", "protein_coding"])
    # all example genes are protein_coding, so identical result to default run
    with open(out / "pairs.tsv", newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    assert len(rows) == 2


def test_inspect(tmp_path, capsys):
    rc = main(["inspect", "-g", str(EXAMPLE)])
    assert rc == 0
    out = capsys.readouterr().out
    assert "feature types" in out
    assert "gene-type used       : gene" in out
    assert "gene rows            : 8" in out
    assert "ncRNA=1" in out
    assert "protein_coding=8" in out


def test_seqid_filter(tmp_path):
    gff = tmp_path / "two_chr.gff3"
    gff.write_text(
        "##gff-version 3\n"
        "chr1\tsim\tgene\t1000\t2000\t.\t-\t.\tID=A;Name=A;biotype=protein_coding\n"
        "chr1\tsim\tgene\t2500\t3500\t.\t+\t.\tID=B;Name=B;biotype=protein_coding\n"
        "chr2\tsim\tgene\t1000\t2000\t.\t-\t.\tID=C;Name=C;biotype=protein_coding\n"
        "chr2\tsim\tgene\t2500\t3500\t.\t+\t.\tID=D;Name=D;biotype=protein_coding\n",
        encoding="utf-8",
    )
    out = tmp_path / "out"
    main(["find", "-g", str(gff), "-o", str(out), "--seqids", "chr1"])
    with open(out / "pairs.tsv", newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    assert len(rows) == 1 and rows[0]["left_id"] == "A"
