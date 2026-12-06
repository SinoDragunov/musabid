"""Unit tests for head-to-head pair identification."""

from musabid.gff import Feature, Gene, parse_gff
from musabid.pairs import (
    annotate_blocks,
    apply_biotype_filter,
    find_head_to_head_pairs,
)


def g(seqid, start, end, strand, gid, biotype="protein_coding"):
    return Gene(seqid, start, end, strand, gid, gid, biotype)


def test_divergent_pair_identified():
    genes = [g("chr1", 1000, 2000, "-", "A"), g("chr1", 2500, 3500, "+", "B")]
    pairs = find_head_to_head_pairs(genes)
    assert len(pairs) == 1
    pair = pairs[0]
    assert pair.tss_dist == 500            # B.start - A.end
    assert pair.intergenic_len == 499
    assert pair.promoter_region == (2000, 2500)
    assert pair.promoter_len == 501


def test_convergent_and_tandem_ignored():
    genes = [
        g("chr1", 1000, 1100, "+", "E"),   # tail-to-tail with F (E-F adjacent: +,-)
        g("chr1", 1200, 1300, "-", "F"),
        g("chr1", 5000, 5100, "+", "G"),   # tandem
        g("chr1", 5200, 5300, "+", "H"),
    ]
    # F(-)..G(+) would be divergent but its TSS distance (3700 bp)
    # exceeds the default 2000 bp window.
    assert find_head_to_head_pairs(genes) == []


def test_distance_thresholds():
    genes = [
        g("chr1", 1000, 2000, "-", "A"),
        g("chr1", 2500, 3500, "+", "B"),   # dist 500
        g("chr1", 4000, 4100, "-", "C"),
        g("chr1", 4150, 4200, "+", "D"),   # dist 150
    ]
    assert len(find_head_to_head_pairs(genes, min_tss_dist=1, max_tss_dist=2000)) == 2
    assert len(find_head_to_head_pairs(genes, min_tss_dist=1, max_tss_dist=400)) == 1
    assert len(find_head_to_head_pairs(genes, min_tss_dist=200, max_tss_dist=400)) == 0


def test_overlapping_bodies_excluded_by_default():
    genes = [g("chr1", 6000, 6500, "-", "A"), g("chr1", 6400, 7000, "+", "B")]
    # tss_dist = 6400 - 6500 = -100 < min_tss_dist(1) -> excluded
    assert find_head_to_head_pairs(genes) == []


def test_adjacency_broken_by_middle_gene():
    genes = [
        g("chr1", 1000, 2000, "-", "A"),
        g("chr1", 2100, 2200, "+", "X"),   # intervening gene: A pairs with X, not with B
        g("chr1", 2500, 3500, "+", "B"),
    ]
    labels = {p.label for p in find_head_to_head_pairs(genes)}
    assert labels == {"A--X"}   # A--B is NOT formed


def test_annotate_blocks():
    genes = [
        g("chr1", 4000, 4100, "-", "C"),
        g("chr1", 4150, 4200, "+", "D"),
    ]
    pairs = find_head_to_head_pairs(genes)
    features = [
        Feature("chr1", 4120, 4130, "-", "ncRNA"),
        Feature("chr1", 4300, 4310, "+", "repeat_region"),  # outside the gap
        Feature("chr1", 4050, 4060, "+", "gene"),           # gene type never blocks
    ]
    annotate_blocks(pairs, features, ("ncRNA", "transposable_element", "repeat_region"))
    assert pairs[0].blocked == ["ncRNA"]

    annotate_blocks(pairs, [], ())
    assert pairs[0].blocked == ["ncRNA"]  # no-op with empty inputs


def test_biotype_filter():
    genes = [
        g("chr1", 1000, 2000, "-", "A", "protein_coding"),
        g("chr1", 2500, 3500, "+", "B", "protein_coding"),
        g("chr1", 4000, 4100, "-", "C", "lncRNA"),
        g("chr1", 4150, 4200, "+", "D", "protein_coding"),
    ]
    pairs = find_head_to_head_pairs(genes)
    filtered = apply_biotype_filter(pairs, ["protein_coding"])
    assert len(filtered) == 1 and filtered[0].label == "A--B"
    assert len(apply_biotype_filter(pairs, [])) == 2


def test_chromosome_boundary_respected():
    genes = [
        g("chr1", 1000, 2000, "-", "A"),
        g("chr2", 2500, 3500, "+", "B"),
    ]
    assert find_head_to_head_pairs(genes) == []
