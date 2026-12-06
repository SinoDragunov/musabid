"""Command-line interface for musabid."""

from __future__ import annotations

import argparse
import logging
import sys
from pathlib import Path

from . import __version__
from .extract import extract_promoters
from .gff import parse_gff
from .pairs import (
    Pair,
    annotate_blocks,
    apply_biotype_filter,
    find_head_to_head_pairs,
)
from .report import (
    bin_counts,
    write_excluded_tsv,
    write_pairs_tsv,
    write_promoters_bed,
    write_run_summary,
)

# Distance distribution in the console summary is always computed over
# head-to-head pairs up to this TSS distance, independently of --max-tss-dist.
_SUMMARY_MAX_DIST = 5000

LOG = logging.getLogger("musabid")


def _split_csv(value: str) -> list:
    return [item.strip() for item in value.split(",") if item.strip()]


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="musabid",
        description=(
            "MusaBiD - identify head-to-head (bidirectional-promoter) gene "
            "pairs in a GFF3 annotation. Tuned for banana (Musa) but "
            "annotation-generic."
        ),
    )
    parser.add_argument("--version", action="version", version=f"musabid {__version__}")
    sub = parser.add_subparsers(dest="command", required=True)

    inspect = sub.add_parser("inspect", help="pre-flight summary of a GFF3 annotation")
    inspect.add_argument("-g", "--gff3", required=True, help="input GFF3 annotation")
    inspect.add_argument("--gene-type", default="gene",
                         help="preferred GFF3 feature type for gene models (default: gene)")

    find = sub.add_parser("find", help="find head-to-head gene pairs in a GFF3")
    find.add_argument("-g", "--gff3", required=True, help="input GFF3 annotation")
    find.add_argument("-o", "--outdir", default="musabid_out", help="output directory (default: musabid_out)")
    find.add_argument("-f", "--fasta", default=None, help="optional genome FASTA; extracts promoter sequences")
    find.add_argument("--flank", type=int, default=0, help="extra bases beyond each TSS for FASTA extraction (default: 0)")
    find.add_argument("--min-tss-dist", type=int, default=1, help="minimum TSS distance (default: 1, i.e. non-overlapping bodies)")
    find.add_argument("--max-tss-dist", type=int, default=2000, help="maximum TSS distance for reported pairs (default: 2000)")
    find.add_argument("--gene-type", default="gene", help="GFF3 feature type used as gene model (default: gene; falls back to mRNA/transcript)")
    find.add_argument("--no-collapse", action="store_true",
                      help="do NOT merge mRNA/transcript isoforms sharing a Parent gene (default: merge)")
    find.add_argument("--seqids", default=None,
                      help="comma-separated seqids to analyze (default: all, e.g. chr01,chr02,...,chr11 to skip organelles)")
    find.add_argument("--biotype", default=None, help="comma-separated biotypes both pair members must carry (default: no filter)")
    find.add_argument("--block-types", default="ncRNA,transposable_element,repeat_region",
                      help="comma-separated feature types that exclude a pair when overlapping its intergenic region; empty string disables (default: ncRNA,transposable_element,repeat_region)")
    find.add_argument("--soft-block", action="store_true",
                      help="keep blocked pairs and mark them in pairs.tsv instead of excluding them")
    find.add_argument("-v", "--verbose", action="store_true", help="debug logging to stderr")
    return parser


def _inspect(args) -> int:
    from .gff import inspect_gff

    info = inspect_gff(args.gff3, gene_type=args.gene_type)
    print(f"musabid inspect - {args.gff3}")
    print(f"total feature lines  : {info['total_features']}")
    print("feature types        : " + ", ".join(f"{k}={v}" for k, v in info["type_counts"].items()))
    seqid_list = ", ".join(info["seqids"][:15]) + (" ..." if len(info["seqids"]) > 15 else "")
    print(f"seqids ({info['seqid_count']})          : {seqid_list}")
    fallback_note = "  <-- no 'gene' rows; falling back to this type" if info["fallback_used"] else ""
    print(f"gene-type used       : {info['gene_type_used']}{fallback_note}")
    print(f"gene rows            : {info['gene_rows']}")
    strands = info["strands"]
    print(f"strand distribution  : +={strands.get('+', 0)}  -={strands.get('-', 0)}  unstranded={strands.get('.', 0)}")
    print("biotype values       : " + (", ".join(f"{k}={v}" for k, v in info["biotypes"].items()) or "(none found)"))
    if info["mrna_total"]:
        print(f"mRNA rows            : {info['mrna_total']}")
        print(f"distinct Parent genes: {info['distinct_parents']}"
              f"  (multi-transcript genes: {info['multi_transcript_genes']})")
    return 0


def _find(args) -> int:
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    genes, features, stats = parse_gff(args.gff3, gene_type=args.gene_type,
                                       collapse_mrna=not args.no_collapse)

    seqid_filter = _split_csv(args.seqids) if args.seqids else []
    if seqid_filter:
        keep_seqids = set(seqid_filter)
        genes = [g for g in genes if g.seqid in keep_seqids]
        features = [f for f in features if f.seqid in keep_seqids]

    # Distance distribution over a fixed wide window (see _SUMMARY_MAX_DIST).
    all_pairs = find_head_to_head_pairs(genes, min_tss_dist=1, max_tss_dist=_SUMMARY_MAX_DIST)

    # Reported pairs under the user's distance thresholds.
    pairs = find_head_to_head_pairs(genes, args.min_tss_dist, args.max_tss_dist)

    biotypes = _split_csv(args.biotype) if args.biotype else []
    if biotypes:
        all_pairs = apply_biotype_filter(all_pairs, biotypes)
        pairs = apply_biotype_filter(pairs, biotypes)

    block_types = _split_csv(args.block_types) if args.block_types else []
    annotate_blocks(pairs, features, block_types)

    excluded: list = []
    kept: list = []
    for pair in pairs:
        if pair.blocked and not args.soft_block:
            pair.excluded_reason = "blocked_by:" + ",".join(pair.blocked)
            excluded.append(pair)
        else:
            kept.append(pair)

    pairs_path = outdir / "pairs.tsv"
    excluded_path = outdir / "excluded.tsv"
    bed_path = outdir / "promoters.bed"
    write_pairs_tsv(pairs_path, kept)
    write_excluded_tsv(excluded_path, excluded)
    write_promoters_bed(bed_path, kept)

    fasta_path = None
    if args.fasta:
        fasta_path = outdir / "promoters.fa"
        n_written = extract_promoters(args.fasta, kept, fasta_path, flank=args.flank)
        LOG.info("extracted %d promoter sequences to %s", n_written, fasta_path)

    bins = bin_counts(all_pairs, max_bin=_SUMMARY_MAX_DIST)

    info = {
        "musabid_version": __version__,
        "input_gff": str(Path(args.gff3).resolve()),
        "gene_type_used": stats.gene_type_used,
        "total_features": stats.total_features,
        "gene_rows": stats.gene_rows,
        "genes_parsed": stats.genes_parsed,
        "skipped_no_strand": stats.skipped_no_strand,
        "duplicate_ids": stats.duplicate_ids,
        "collapsed": stats.collapsed,
        "multi_transcript_genes": stats.multi_transcript_genes,
        "mixed_strand_genes": stats.mixed_strand_genes,
        "seqid_filter": ",".join(seqid_filter) or "all",
        "min_tss_dist": args.min_tss_dist,
        "max_tss_dist": args.max_tss_dist,
        "biotype_filter": ",".join(biotypes) or "none",
        "block_types": ",".join(block_types) or "none",
        "soft_block": args.soft_block,
        "candidates": len(pairs),
        "blocked_excluded": len(excluded),
        "kept": len(kept),
        "bin_counts": bins,
        "outputs": {
            "pairs": str(pairs_path),
            "excluded": str(excluded_path),
            "promoters_bed": str(bed_path),
            "promoters_fasta": str(fasta_path) if fasta_path else "none",
        },
    }
    write_run_summary(outdir / "run_summary.txt", info)

    # Console summary
    print(f"musabid {__version__} - head-to-head gene pair finder")
    print(f"input GFF3          : {args.gff3}")
    print(f"gene-type feature   : {stats.gene_type_used} (rows={stats.gene_rows})")
    collapse_note = ""
    if stats.collapsed:
        collapse_note = (f"  [collapsed to genes: {stats.multi_transcript_genes} multi-transcript,"
                         f" {stats.mixed_strand_genes} mixed-strand]")
    print(f"genes parsed        : {stats.genes_parsed}"
          f"  (skipped no-strand={stats.skipped_no_strand}, duplicate ids={stats.duplicate_ids}){collapse_note}")
    if seqid_filter:
        print(f"seqid filter        : {','.join(seqid_filter)}  ({len(genes)} genes kept)")
    if biotypes:
        print(f"biotype filter      : {','.join(biotypes)}")
    print(f"TSS distance window : {args.min_tss_dist}..{args.max_tss_dist} bp")
    print(f"candidate pairs     : {len(pairs)}")
    print(f"  blocked/excluded  : {len(excluded)}  (feature types: {','.join(block_types) or 'none'})")
    print(f"  kept              : {len(kept)}")
    print("distance distribution (all head-to-head pairs, <= %d bp, pre-block):" % _SUMMARY_MAX_DIST)
    for label in ("1-500 bp", "501-1000 bp", "1001-2000 bp", f"2001-{_SUMMARY_MAX_DIST} bp"):
        print(f"  {label:<14}: {bins[label]}")
    print(f"outputs             : {outdir}")
    print(f"  pairs.tsv, excluded.tsv, promoters.bed, run_summary.txt"
          + (", promoters.fa" if fasta_path else ""))
    return 0


def main(argv=None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    logging.basicConfig(
        level=logging.DEBUG if getattr(args, "verbose", False) else logging.INFO,
        format="[%(levelname)s] %(message)s",
        stream=sys.stderr,
    )
    if args.command == "find":
        return _find(args)
    if args.command == "inspect":
        return _inspect(args)
    parser.error(f"unknown command: {args.command}")
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
