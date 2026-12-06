"""Minimal, dependency-free GFF3 parser for gene annotations.

Keeps only what pair-finding needs: for every feature of the chosen gene
type we retain seqid/start/end/strand plus a best-effort ID, name and
biotype derived from common attribute keys.
"""

from __future__ import annotations

import gzip
from collections import Counter
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Tuple

_ID_KEYS = ("ID", "id", "gene_id", "locus_tag", "transcript_id")
_NAME_KEYS = ("Name", "name", "gene_name", "symbol")
_BIOTYPE_KEYS = ("biotype", "gene_biotype", "type")


@dataclass(frozen=True)
class Gene:
    """A gene model reduced to the fields pair-finding needs."""

    seqid: str
    start: int  # 1-based, inclusive
    end: int    # 1-based, inclusive
    strand: str  # '+' or '-' ('.' features are skipped)
    id: str
    name: str
    biotype: str
    source: str = "."

    @property
    def tss(self) -> int:
        """5' coordinate of the gene model (TSS proxy).

        For a '-' strand gene the 5' end is the *end* coordinate;
        for a '+' strand gene it is the *start* coordinate.
        """
        return self.end if self.strand == "-" else self.start

    @property
    def tes(self) -> int:
        """3' coordinate of the gene model (TES proxy)."""
        return self.start if self.strand == "-" else self.end

    @property
    def length(self) -> int:
        return self.end - self.start + 1


@dataclass(frozen=True)
class Feature:
    """Any GFF3 line retained for overlap screening (e.g. ncRNA, TE)."""

    seqid: str
    start: int
    end: int
    strand: str
    ftype: str


def parse_attributes(attr_str: str) -> Dict[str, str]:
    """Parse a GFF3 column-9 attribute string into a dict (first value per key)."""
    attrs: Dict[str, str] = {}
    for chunk in attr_str.split(";"):
        if not chunk or "=" not in chunk:
            continue
        key, _, value = chunk.partition("=")
        key = key.strip()
        value = value.split(",")[0].strip()
        if key and value:
            attrs[key] = value
    return attrs


def _first(attrs: Dict[str, str], keys: Iterable[str]) -> str:
    for key in keys:
        if key in attrs:
            return attrs[key]
    return ""


@dataclass
class ParseStats:
    total_features: int = 0
    gene_type_used: str = "gene"
    gene_rows: int = 0
    genes_parsed: int = 0
    skipped_no_strand: int = 0
    duplicate_ids: int = 0
    collapsed: bool = False
    multi_transcript_genes: int = 0
    mixed_strand_genes: int = 0


def _open_gff(path: Path):
    """Open a GFF3 as text, transparently handling .gz compression."""
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open("r", encoding="utf-8", errors="replace")


def inspect_gff(path, gene_type: str = "gene") -> dict:
    """Pre-flight statistics for a GFF3, without building gene models.

    Answers the questions that matter before a pair-finding run: which
    feature types exist, whether 'gene' rows are present (or a fallback
    to mRNA/transcript is needed), strand completeness, biotype values,
    and -- for mRNA-based annotations -- how many transcripts share a
    Parent gene (multi-transcript redundancy).
    """
    from collections import Counter

    type_counts = Counter()
    seqid_counts = Counter()
    row_biotypes = {"gene": Counter(), "mRNA": Counter(), "transcript": Counter()}
    row_strands = {"gene": Counter(), "mRNA": Counter(), "transcript": Counter()}
    parents = Counter()
    total = 0

    with _open_gff(Path(path)) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line or line.startswith("#"):
                continue
            cols = line.split("\t")
            if len(cols) < 9:
                continue
            total += 1
            seqid, _source, ftype, _s, _e, _score, strand, _phase, attr_s = cols[:9]
            type_counts[ftype] += 1
            seqid_counts[seqid] += 1
            if ftype in row_biotypes:
                attrs = parse_attributes(attr_s)
                row_biotypes[ftype][_first(attrs, _BIOTYPE_KEYS) or ftype] += 1
                row_strands[ftype][strand] += 1
                if ftype == "mRNA":
                    parent = attrs.get("Parent", "")
                    if parent:
                        parents[parent] += 1

    chosen = gene_type if row_biotypes.get(gene_type) else None
    fallback = False
    if chosen is None:
        for fb in ("mRNA", "transcript"):
            if row_biotypes.get(fb):
                chosen = fb
                fallback = True
                break
    chosen = chosen or gene_type

    seqids = sorted(seqid_counts)
    return {
        "total_features": total,
        "type_counts": dict(type_counts.most_common(20)),
        "seqid_count": len(seqids),
        "seqids": seqids,
        "gene_type_used": chosen,
        "fallback_used": fallback,
        "gene_rows": sum(row_biotypes[chosen].values()),
        "strands": dict(row_strands[chosen]),
        "biotypes": dict(row_biotypes[chosen].most_common(20)),
        "mrna_total": sum(row_biotypes["mRNA"].values()),
        "distinct_parents": len(parents),
        "multi_transcript_genes": sum(1 for v in parents.values() if v > 1),
    }


def parse_gff(path, gene_type: str = "gene", collapse_mrna: bool = True) -> Tuple[List[Gene], List[Feature], ParseStats]:
    """Parse a GFF3 file into (genes, features, stats).

    * ``genes``      -- gene models of the selected type (fallback: mRNA/transcript).
    * ``features``   -- every feature line, used later for overlap screening.
    * ``stats``      -- counters for the console/log summary.

    When the selected feature type is mRNA/transcript and
    ``collapse_mrna`` is true (the default), transcripts sharing the same
    ``Parent`` gene are merged into one gene model: min start, max end,
    majority strand. This avoids spurious pairs between isoforms of the
    same gene, which matters for annotations like the Banana Genome Hub
    one that carry no ``gene`` rows.
    """
    p = Path(path)
    stats = ParseStats()
    features: List[Feature] = []
    by_type: Dict[str, List[Tuple[str, int, int, str, Dict[str, str]]]] = {}

    fallback_used = False
    with _open_gff(p) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line or line.startswith("#"):
                continue
            cols = line.split("\t")
            if len(cols) < 9:
                continue
            seqid, source, ftype, start_s, end_s, _score, strand, _phase, attr_s = cols[:9]
            try:
                start, end = int(start_s), int(end_s)
            except ValueError:
                continue
            if start > end:
                start, end = end, start
            stats.total_features += 1
            features.append(Feature(seqid, start, end, strand, ftype))
            if ftype == gene_type or (ftype in ("mRNA", "transcript")):
                by_type.setdefault(ftype, []).append(
                    (seqid, start, end, strand, parse_attributes(attr_s))
                )

    chosen = gene_type if gene_type in by_type else None
    if chosen is None:
        for fb in ("mRNA", "transcript"):
            if fb in by_type:
                chosen = fb
                fallback_used = True
                break
    if chosen is None:
        chosen = gene_type  # no gene rows at all; report zero genes
    stats.gene_type_used = chosen
    stats.gene_rows = len(by_type.get(chosen, []))

    genes: List[Gene] = []
    seen_ids: set = set()
    rows = by_type.get(chosen, [])

    if collapse_mrna and chosen in ("mRNA", "transcript"):
        stats.collapsed = True
        groups: Dict[str, dict] = {}
        order: List[str] = []
        for seqid, start, end, strand, attrs in rows:
            parent = attrs.get("Parent", "").strip()
            if not parent:
                parent = "__t__" + (_first(attrs, _ID_KEYS) or f"{seqid}:{start}-{end}")
            grp = groups.get(parent)
            if grp is None:
                groups[parent] = {
                    "seqid": seqid, "start": start, "end": end,
                    "strands": Counter([strand]),
                    "first_id": _first(attrs, _ID_KEYS),
                    "first_name": _first(attrs, _NAME_KEYS),
                    "biotype": _first(attrs, _BIOTYPE_KEYS) or chosen,
                    "n": 1,
                }
                order.append(parent)
            else:
                grp["start"] = min(grp["start"], start)
                grp["end"] = max(grp["end"], end)
                grp["strands"][strand] += 1
                grp["n"] += 1
        for parent in order:
            grp = groups[parent]
            strand = grp["strands"].most_common(1)[0][0]
            if strand not in ("+", "-"):
                strand = "+"
            if len(grp["strands"]) > 1:
                stats.mixed_strand_genes += 1
            if grp["n"] > 1:
                stats.multi_transcript_genes += 1
            gid = parent if not parent.startswith("__t__") else (grp["first_id"] or parent)
            if gid in seen_ids:
                stats.duplicate_ids += 1
            seen_ids.add(gid)
            genes.append(Gene(grp["seqid"], grp["start"], grp["end"], strand,
                              gid, grp["first_name"] or gid, grp["biotype"]))
    else:
        for seqid, start, end, strand, attrs in rows:
            if strand not in ("+", "-"):
                stats.skipped_no_strand += 1
                continue
            gid = _first(attrs, _ID_KEYS) or f"{seqid}:{start}-{end}"
            if gid in seen_ids:
                stats.duplicate_ids += 1
            seen_ids.add(gid)
            name = _first(attrs, _NAME_KEYS) or gid
            biotype = _first(attrs, _BIOTYPE_KEYS) or chosen
            genes.append(Gene(seqid, start, end, strand, gid, name, biotype))

    stats.genes_parsed = len(genes)
    return genes, features, stats
