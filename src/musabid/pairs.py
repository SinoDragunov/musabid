"""Head-to-head (divergent) gene pair identification.

Definition used here (the classic bidirectional-promoter arrangement):

    <-| A |------ intergenic ------| B |->
      TSS_A (A.end)           (B.start) TSS_B

* the left gene A is on the '-' strand (its 5' end is A.end),
* the right gene B is on the '+' strand (its 5' end is B.start),
* both 5' ends face the intergenic region, so transcription diverges.

TSS distance = B.start - A.end  (1-based TSS points, inclusive).
Intergenic length = B.start - A.end - 1  (negative when bodies overlap).
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Iterable, List, Optional, Sequence, Tuple

from .gff import Feature, Gene


@dataclass
class Pair:
    seqid: str
    left: Gene    # '-' strand gene
    right: Gene   # '+' strand gene
    tss_dist: int        # right.tss - left.tss  (>= 1 for non-overlapping bodies)
    intergenic_len: int  # bases strictly between the two gene bodies
    blocked: List[str] = field(default_factory=list)  # feature types overlapping the gap
    excluded_reason: str = ""

    @property
    def promoter_region(self) -> Tuple[int, int]:
        """1-based inclusive span between the two TSSs (both ends included)."""
        return (self.left.tss, self.right.tss)

    @property
    def promoter_len(self) -> int:
        return self.tss_dist + 1

    @property
    def label(self) -> str:
        return f"{self.left.id}--{self.right.id}"


def sort_genes(genes: Iterable[Gene]) -> List[Gene]:
    """Deterministic genome order: (seqid, start, end, id)."""
    return sorted(genes, key=lambda g: (g.seqid, g.start, g.end, g.id))


def find_head_to_head_pairs(
    genes: Iterable[Gene],
    min_tss_dist: int = 1,
    max_tss_dist: int = 2000,
) -> List[Pair]:
    """Scan adjacent genes per chromosome for head-to-head candidates.

    Adjacency is computed over the full gene list *before* any biotype
    filtering, so intervening genes of any kind break adjacency. Pairs are
    kept when ``min_tss_dist <= tss_dist <= max_tss_dist``.
    """
    ordered = sort_genes(genes)
    pairs: List[Pair] = []
    for i in range(len(ordered) - 1):
        a, b = ordered[i], ordered[i + 1]
        if a.seqid != b.seqid:
            continue
        if a.strand != "-" or b.strand != "+":
            continue
        tss_dist = b.tss - a.tss  # == b.start - a.end
        if tss_dist < min_tss_dist or tss_dist > max_tss_dist:
            continue
        intergenic = b.start - a.end - 1
        pairs.append(Pair(a.seqid, a, b, tss_dist, intergenic))
    return pairs


def annotate_blocks(
    pairs: List[Pair],
    features: Sequence[Feature],
    block_types: Iterable[str] = ("ncRNA", "transposable_element", "repeat_region"),
) -> None:
    """Flag pairs whose intergenic region overlaps features of ``block_types``.

    Only the strictly intergenic bases are screened (the gene bodies
    themselves can never block their own pair). Mutates pairs in place.
    """
    types = {t for t in block_types if t}
    if not types or not features:
        return
    for pair in pairs:
        lo = pair.left.end + 1
        hi = pair.right.start - 1
        if lo > hi:  # overlapping bodies: nothing strictly intergenic
            continue
        hits = []
        for f in features:
            if f.seqid != pair.seqid or f.ftype not in types:
                continue
            if f.start <= hi and f.end >= lo:
                hits.append(f.ftype)
        pair.blocked = sorted(set(hits))


def apply_biotype_filter(pairs: List[Pair], biotypes: Iterable[str]) -> List[Pair]:
    """Keep pairs whose both members carry one of the given biotypes."""
    keep = {b for b in biotypes if b}
    if not keep:
        return list(pairs)
    return [p for p in pairs if p.left.biotype in keep and p.right.biotype in keep]
