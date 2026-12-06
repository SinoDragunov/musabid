"""Extraction of promoter-region sequences from a genome FASTA.

Pure-Python single-pass implementation: records are streamed from the
FASTA file (memory stays low even for large plant genomes) and regions
for the pairs on the current record are sliced out on the fly. No
third-party dependencies.
"""

from __future__ import annotations

import logging
from pathlib import Path
from typing import Dict, Iterable, List, Sequence

from .pairs import Pair

LOG = logging.getLogger("musabid")


def extract_promoters(
    fasta_path: str,
    pairs: Sequence[Pair],
    out_path,
    flank: int = 0,
) -> int:
    """Write one FASTA record per pair spanning [left.tss-flank, right.tss+flank].

    Region coordinates are 1-based inclusive; they are clipped to the
    chromosome bounds. Pairs whose seqid is absent from the FASTA are
    skipped (logged). Returns the number of records written.
    """
    by_seqid: Dict[str, List[Pair]] = {}
    for pair in pairs:
        by_seqid.setdefault(pair.seqid, []).append(pair)

    out = Path(out_path)
    written = 0
    missing = 0
    found_seqids: set = set()

    def flush_record(name: str, parts: List[bytes]) -> None:
        nonlocal written
        seq = b"".join(parts).replace(b"\r", b"").replace(b"\n", b"")
        for pair in by_seqid.get(name, []):
            start = max(0, pair.left.tss - 1 - flank)   # 0-based half-open
            end = min(len(seq), pair.right.tss + flank)
            if end <= start:
                LOG.warning("empty region for %s on %s; skipped", pair.label, name)
                continue
            s = seq[start:end].decode("ascii")
            fh.write(f">{pair.label} {pair.seqid}:{start + 1}-{end}\n")
            for i in range(0, len(s), 80):
                fh.write(s[i:i + 80] + "\n")
            written += 1

    with open(fasta_path, "rb") as fh_src, out.open("w", encoding="utf-8") as fh:
        name = None
        parts: List[bytes] = []
        for raw in fh_src:
            if raw.startswith(b">"):
                if name is not None:
                    flush_record(name, parts)
                name = raw[1:].decode("ascii", "replace").strip().split()[0]
                parts = []
                found_seqids.add(name)
            else:
                parts.append(raw)
        if name is not None:
            flush_record(name, parts)

    missing = sum(1 for seqid in by_seqid if seqid not in found_seqids)
    if missing:
        LOG.warning("%d pair seqid(s) not found in the FASTA (skipped)", missing)
    return written
