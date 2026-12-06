"""Output writers: TSV tables, BED, and run summary."""

from __future__ import annotations

import csv
import json
from pathlib import Path
from typing import Dict, Iterable, List, Sequence, Tuple

from .pairs import Pair

PAIR_COLUMNS = [
    "seqid",
    "left_id", "left_name", "left_biotype", "left_start", "left_end", "left_strand", "left_tss",
    "right_id", "right_name", "right_biotype", "right_start", "right_end", "right_strand", "right_tss",
    "tss_dist", "intergenic_len", "promoter_len", "blocked_types",
]


def pair_row(pair: Pair) -> List[str]:
    ls, rs = pair.left, pair.right
    return [
        pair.seqid,
        ls.id, ls.name, ls.biotype, str(ls.start), str(ls.end), ls.strand, str(ls.tss),
        rs.id, rs.name, rs.biotype, str(rs.start), str(rs.end), rs.strand, str(rs.tss),
        str(pair.tss_dist), str(pair.intergenic_len), str(pair.promoter_len),
        ",".join(pair.blocked),
    ]


def write_pairs_tsv(path, pairs: Sequence[Pair]) -> None:
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(PAIR_COLUMNS)
        for pair in pairs:
            w.writerow(pair_row(pair))


def write_excluded_tsv(path, pairs: Sequence[Pair]) -> None:
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(PAIR_COLUMNS + ["excluded_reason"])
        for pair in pairs:
            w.writerow(pair_row(pair) + [pair.excluded_reason])


def write_promoters_bed(path, pairs: Sequence[Pair]) -> None:
    """BED6 of the TSS-to-TSS region (both TSSs included) for each kept pair."""
    with open(path, "w", newline="", encoding="utf-8") as fh:
        for pair in pairs:
            start, end = pair.promoter_region
            fh.write(f"{pair.seqid}\t{start - 1}\t{end}\t{pair.label}\t0\t.\n")


def bin_counts(pairs: Sequence[Pair], max_bin: int = 5000) -> Dict[str, int]:
    """Distance distribution of all pairs with tss_dist <= max_bin."""
    edges = [(0, 500), (500, 1000), (1000, 2000), (2000, max_bin)]
    counts = {f"{lo + 1}-{hi} bp": 0 for lo, hi in edges}
    for pair in pairs:
        d = pair.tss_dist
        for lo, hi in edges:
            if lo < d <= hi:
                counts[f"{lo + 1}-{hi} bp"] += 1
                break
    return counts


def write_run_summary(path, info: Dict[str, object]) -> None:
    with open(path, "w", encoding="utf-8") as fh:
        for key, value in info.items():
            if isinstance(value, (dict, list)):
                value = json.dumps(value, ensure_ascii=False)
            fh.write(f"{key}={value}\n")
