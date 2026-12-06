"""Unit tests for pure-Python promoter FASTA extraction."""

from musabid.extract import extract_promoters
from musabid.gff import Gene
from musabid.pairs import Pair


def _gene(seqid, start, end, strand, gid):
    return Gene(seqid, start, end, strand, gid, gid, "protein_coding")


def test_extract_promoters(tmp_path):
    fa = tmp_path / "genome.fa"
    fa.write_text(">chr1\nACGTACGTACGT\n>chr2\nTTTTGGGGCCCC\n", encoding="utf-8")

    # a(-): 1..3 -> tss=3 ; b(+): 5..7 -> tss=5 ; region [3,5] 1-based = "GTA"
    a, b = _gene("chr1", 1, 3, "-", "A"), _gene("chr1", 5, 7, "+", "B")
    p1 = Pair("chr1", a, b, 2, 1)
    # c on a seqid that is missing from the FASTA -> skipped
    c, d = _gene("chr9", 1, 3, "-", "C"), _gene("chr9", 5, 7, "+", "D")
    p2 = Pair("chr9", c, d, 2, 1)

    out = tmp_path / "promoters.fa"
    n = extract_promoters(str(fa), [p1, p2], str(out))
    assert n == 1
    text = out.read_text(encoding="utf-8")
    assert text == ">A--B chr1:3-5\nGTA\n"


def test_extract_promoters_with_flank(tmp_path):
    fa = tmp_path / "genome.fa"
    fa.write_text(">chr1\nACGTACGTACGT\n", encoding="utf-8")
    a, b = _gene("chr1", 1, 3, "-", "A"), _gene("chr1", 5, 7, "+", "B")
    pair = Pair("chr1", a, b, 2, 1)
    out = tmp_path / "promoters.fa"
    extract_promoters(str(fa), [pair], str(out), flank=1)
    text = out.read_text(encoding="utf-8")
    # [3,5] with flank 1 -> 0-based [1,6) = "CGTAC"
    assert text == ">A--B chr1:2-6\nCGTAC\n"


def test_extract_clips_to_chromosome_bounds(tmp_path):
    fa = tmp_path / "genome.fa"
    fa.write_text(">chr1\nACGT\n", encoding="utf-8")
    # pair beyond the chromosome end: tss 3..10 -> clipped to len(seq)=4
    a, b = _gene("chr1", 1, 3, "-", "A"), _gene("chr1", 8, 10, "+", "B")
    pair = Pair("chr1", a, b, 7, 4)
    out = tmp_path / "promoters.fa"
    n = extract_promoters(str(fa), [pair], str(out))
    assert n == 1
    text = out.read_text(encoding="utf-8")
    assert text == ">A--B chr1:3-4\nGT\n"
