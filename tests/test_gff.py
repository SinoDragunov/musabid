"""Unit tests for the GFF3 parser."""

from musabid.gff import Gene, parse_attributes, parse_gff

SAMPLE = """##gff-version 3
chr1\tsim\tgene\t1000\t2000\t.\t-\t.\tID=gA;Name=GeneA;biotype=protein_coding
chr1\tsim\tgene\t2500\t3500\t.\t+\t.\tID=gB;Name=GeneB;biotype=protein_coding
chr1\tsim\tgene\t4000\t4100\t.\t.\t.\tID=gC;Name=GeneC;biotype=protein_coding
chr1\tsim\tgene\t4150\t4200\t.\t+\t.\tgene_id=gD;gene_biotype=protein_coding
chr1\tsim\tncRNA\t4120\t4130\t.\t-\t.\tID=nc1;Name=NcRNA1
"""


def test_parse_attributes():
    attrs = parse_attributes("ID=gA;Name=GeneA;biotype=protein_coding;Alias=a,b")
    assert attrs == {"ID": "gA", "Name": "GeneA", "biotype": "protein_coding", "Alias": "a"}


def test_parse_gff_counts(tmp_path):
    gff = tmp_path / "mini.gff3"
    gff.write_text(SAMPLE, encoding="utf-8")
    genes, features, stats = parse_gff(str(gff))

    assert stats.total_features == 5
    assert stats.gene_type_used == "gene"
    assert stats.gene_rows == 4
    assert stats.genes_parsed == 3          # gC has no strand -> skipped
    assert stats.skipped_no_strand == 1
    assert [g.id for g in genes] == ["gA", "gB", "gD"]
    assert {f.ftype for f in features} == {"gene", "ncRNA"}


def test_gzipped_gff(tmp_path):
    import gzip
    gff = tmp_path / "mini.gff3.gz"
    with gzip.open(gff, "wt", encoding="utf-8") as fh:
        fh.write(SAMPLE)
    genes, _features, stats = parse_gff(str(gff))
    assert stats.genes_parsed == 3
    assert [g.id for g in genes] == ["gA", "gB", "gD"]


def test_tss_direction():
    minus = Gene("chr1", 1000, 2000, "-", "gA", "GeneA", "protein_coding")
    plus = Gene("chr1", 2500, 3500, "+", "gB", "GeneB", "protein_coding")
    assert minus.tss == 2000 and minus.tes == 1000
    assert plus.tss == 2500 and plus.tes == 3500


def test_id_fallbacks(tmp_path):
    gff_text = (
        "chr1\tsim\tgene\t1\t100\t.\t+\t.\tlocus_tag=LOC1;symbol=XYZ;type=protein_coding\n"
        "chr1\tsim\tgene\t200\t300\t.\t-\t.\tID=dup;Name=D1\n"
        "chr1\tsim\tgene\t400\t500\t.\t+\t.\tID=dup;Name=D2\n"
    )
    gff = tmp_path / "fallbacks.gff3"
    gff.write_text(gff_text, encoding="utf-8")
    genes, _features, stats = parse_gff(str(gff))
    assert genes[0].id == "LOC1" and genes[0].name == "XYZ" and genes[0].biotype == "protein_coding"
    assert stats.duplicate_ids == 1


MULTI_TRANSCRIPT = """##gff-version 3
chr1\tsim\tmRNA\t1000\t2000\t.\t-\t.\tID=t1.1;Parent=g1;Name=T1.1
chr1\tsim\tmRNA\t1800\t2200\t.\t-\t.\tID=t1.2;Parent=g1;Name=T1.2
chr1\tsim\tmRNA\t2500\t3500\t.\t+\t.\tID=t2.1;Parent=g2;Name=T2.1
"""


def test_mrna_collapse_to_parent_gene(tmp_path):
    gff = tmp_path / "multi.gff3"
    gff.write_text(MULTI_TRANSCRIPT, encoding="utf-8")
    genes, _features, stats = parse_gff(str(gff))
    assert stats.gene_type_used == "mRNA"
    assert stats.collapsed is True
    assert stats.genes_parsed == 2
    assert stats.multi_transcript_genes == 1
    g1 = [g for g in genes if g.id == "g1"][0]
    assert (g1.start, g1.end, g1.strand, g1.tss) == (1000, 2200, "-", 2200)
    assert sorted(g.id for g in genes) == ["g1", "g2"]


def test_no_collapse_keeps_transcripts(tmp_path):
    gff = tmp_path / "multi.gff3"
    gff.write_text(MULTI_TRANSCRIPT, encoding="utf-8")
    genes, _features, stats = parse_gff(str(gff), collapse_mrna=False)
    assert stats.collapsed is False
    assert stats.genes_parsed == 3
    assert sorted(g.id for g in genes) == ["t1.1", "t1.2", "t2.1"]
