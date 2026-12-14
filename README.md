# MusaBiD — Musa bidirectional-promoter gene pair finder

`musabid` (MusaBiD) identifies **head-to-head (divergent) gene pairs** — two
adjacent genes on opposite strands whose 5' ends face each other across a
shared intergenic region — the classic genomic arrangement behind
bidirectional promoters. It is tuned for banana (*Musa*) annotations (e.g.
the DH-Pahang reference) but works on any GFF3.

v0.1 is the annotation-level MVP: pair finding, filtering and reporting.
Epigenome scoring (DNase/ATAC, H3K4me3/H3K27ac/H3K9ac/H3K27me3), DAP-seq
TF evidence and RNA-seq co-expression weighting are planned for v0.2/v0.3
(see Roadmap).

## Definition

```
<-| A |------ intergenic region ------| B |->
  TSS_A = A.end                    TSS_B = B.start

left gene A : '-' strand  (5' end at its end coordinate)
right gene B: '+' strand  (5' end at its start coordinate)
TSS distance = B.start - A.end
```

Pairs are only formed between **adjacent** genes in the annotation (an
intervening gene — of any biotype — breaks adjacency). Convergent
(tail-to-tail), tandem and same-strand arrangements are ignored.

## Install

Zero-dependency (Python >= 3.9), including FASTA extraction:

```bash
pip install -e .              # console command: musabid
# or run without installing:
#   PYTHONPATH=src python -m musabid find ...
```

Run the tests:

```bash
pip install musabid                                              # ordinary users (PyPI)
pip install "git+https://github.com/SinoDragunov/musabid.git"    # or install from GitHub
pip install -e ".[dev]"                                          # developers: editable + test deps
```

## Quick start

```bash
musabid inspect -g examples/mini.gff3          # pre-flight summary (feature types, seqids, biotypes)
musabid find -g examples/mini.gff3 -o demo_out
```

Or with a real banana annotation (e.g. the Banana Genome Hub GFF3, which
has no `gene` rows -- mRNA isoforms are collapsed to their Parent genes
automatically) plus genome FASTA:

```bash
musabid inspect -g musa_acuminata_checked.gff3
musabid find \
  -g musa_acuminata_checked.gff3 \
  -f musa_acuminata_v2_pseudochromosome.fna \
  -o musabid_out \
  --seqids chr01,chr02,chr03,chr04,chr05,chr06,chr07,chr08,chr09,chr10,chr11
```

Note: `-f` needs the whole-genome assembly FASTA (chromosome records
chr01..chr11), not the per-gene `*_gene.fna` file, because promoters lie
outside the gene-body sequences.

## Options (`musabid find`)

| option | default | meaning |
|---|---|---|
| `-g/--gff3` | — (required) | input GFF3 annotation |
| `-o/--outdir` | `musabid_out` | output directory |
| `-f/--fasta` | none | optional genome FASTA → `promoters.fa` |
| `--flank` | 0 | extra bp beyond each TSS for FASTA extraction |
| `--min-tss-dist` | 1 | minimum TSS distance (1 = non-overlapping bodies) |
| `--max-tss-dist` | 2000 | maximum TSS distance for reported pairs |
| `--gene-type` | `gene` | GFF3 feature type used as gene model (falls back to mRNA/transcript) |
| `--no-collapse` | off | keep mRNA/transcript isoforms instead of merging to Parent genes |
| `--seqids` | all | comma-separated seqids to analyze (e.g. chr01..chr11 to skip organelles) |
| `--biotype` | none | comma list; both pair members must match |
| `--block-types` | `ncRNA,transposable_element,repeat_region` | feature types excluding a pair when overlapping its intergenic region; empty string disables |
| `--soft-block` | off | keep blocked pairs, flag them instead of excluding |

## Outputs (in `--outdir`)

* `pairs.tsv` — kept pairs: ids, names, biotypes, coordinates, TSSs,
  `tss_dist`, `intergenic_len`, `promoter_len`, `blocked_types`.
* `excluded.tsv` — rejected pairs with `excluded_reason`.
* `promoters.bed` — BED6 of the TSS-to-TSS region (both TSSs included).
* `promoters.fa` — promoter sequences (only with `-f`).
* `run_summary.txt` — machine-readable key=value run summary (input stats,
  counts, distance bins, output paths).

The console prints the same summary in human-readable form, including the
distance distribution of **all** head-to-head pairs up to 5 kb (computed
independently of `--max-tss-dist`), useful as background for enrichment
analyses.

## Banana-specific notes

* Triploid cultivars (AAA, e.g. Cavendish) are highly heterozygous. Use a
  haploid-resolved annotation such as *M. acuminata* DH-Pahang when you need
  clean TSS positions; for cultivar data, expect allelic duplicate models.
* The Banana Genome Hub checked GFF3 has no `gene` rows (only mRNA/exon/CDS)
  and no biotype attribute. musabid falls back to mRNA and merges isoforms
  sharing a Parent gene automatically (45,719 mRNAs -> 35,159 genes in the
  2026-07-18 checked annotation); `musabid inspect` reports these numbers so
  you can confirm before pairing.
* Annotation quality dominates results. The 1 kb / 2 kb TSS-distance bins
  reported by default match the common conventions for plant bidirectional-
  promoter screens.

## Roadmap

* v0.2 — epigenome evidence: DNase/ATAC bigWig coverage across the shared
  region, H3K4me3/H3K27ac/H3K9ac/H3K27me3 chromatin-state classification,
  per-pair evidence score.
* v0.3 — TF evidence (DAP-seq peaks + motifs), RNA-seq co-expression
  weighting, HTML report per candidate pair.
* v1.0 — packaging, bioconda, benchmark golden set, online resource.

## License

MIT. See [LICENSE](LICENSE).

## Citing MusaBiD

MusaBiD v0.1.0 is archived on Zenodo:

> MusaBiD v0.1.0 (2026). Zenodo. https://doi.org/10.5281/zenodo.24893868

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24893868.svg)](https://doi.org/10.5281/zenodo.24893868)

A machine-readable citation is provided in [CITATION.cff](CITATION.cff).
