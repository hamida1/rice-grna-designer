"""Command line interface: ricegrna design ... / ricegrna offtarget ..."""

from __future__ import annotations

import argparse
import csv
import sys

from . import __version__
from .design import design_guides
from .fetch import GeneRecord, fetch_gene_sequence, read_fasta
from .offtarget import scan_offtargets

REPORT_COLUMNS = [
    "rank",
    "spacer",
    "pam",
    "strand",
    "start_1based",
    "cut_site_1based",
    "gc_percent",
    "score",
    "relative_position",
    "recommended_promoter",
    "warnings",
]


def _load_target(args: argparse.Namespace) -> GeneRecord:
    """Resolve the target from a gene ID, a FASTA file or a literal sequence."""
    if args.gene:
        return fetch_gene_sequence(args.gene, seq_type=args.seq_type, flank=args.flank)
    if args.fasta:
        records = read_fasta(args.fasta)
        if len(records) > 1:
            print(
                f"note: {args.fasta} holds {len(records)} records; using the first "
                f"({records[0].gene_id})",
                file=sys.stderr,
            )
        return records[0]
    return GeneRecord(gene_id="input", sequence=args.sequence.upper(), seq_type="local")


def _print_table(guides, limit: int) -> None:
    header = f"{'#':>3}  {'SPACER (20 nt)':<22}{'PAM':<5}{'STR':<4}{'POS':>8}{'GC%':>7}{'SCORE':>7}"
    print(header)
    print("-" * len(header))
    for rank, guide in enumerate(guides[:limit], start=1):
        print(
            f"{rank:>3}  {guide.spacer:<22}{guide.pam:<5}{guide.strand:<4}"
            f"{guide.start + 1:>8}{guide.gc * 100:>7.0f}{guide.score:>7.1f}"
        )
        if guide.warnings:
            print(f"      ! {'; '.join(guide.warnings)}")


def cmd_design(args: argparse.Namespace) -> int:
    record = _load_target(args)
    coding = record.seq_type in ("cds",) or args.coding

    print(f"Target: {record.gene_id}  ({record.seq_type}, {len(record)} bp)")
    if record.chromosome:
        print(f"Locus:  chr{record.chromosome}:{record.start}-{record.end} "
              f"strand {record.strand}  [{record.assembly}]")
    if record.description:
        print(f"Note:   {record.description}")
    for note in record.notes:
        print(f"        {note}")
    print()

    guides = design_guides(
        record.sequence,
        min_score=args.min_score,
        min_gc=args.min_gc / 100.0,
        max_gc=args.max_gc / 100.0,
        exclude_tttt=args.exclude_tttt,
        top=args.top,
        coding=coding,
    )

    if not guides:
        print("No guides passed the filters. Loosen --min-score or the GC window.")
        return 1

    print(f"{len(guides)} candidate guide(s), best first:\n")
    _print_table(guides, args.show)

    if args.genome:
        print(f"\nScanning {args.genome} for off-targets "
              f"(seed {args.seed}, up to {args.max_mismatches} mismatches)...")
        shortlist = guides[: args.offtarget_top]
        summaries = scan_offtargets(
            [guide.spacer for guide in shortlist],
            args.genome,
            seed_length=args.seed,
            max_mismatches=args.max_mismatches,
        )
        for guide in shortlist:
            summary = summaries.get(guide.spacer)
            if summary:
                guide.offtargets = summary
                counts = " ".join(
                    f"{key}={summary[key]}" for key in sorted(summary) if key.startswith("mm")
                )
                print(f"  {guide.spacer}  {counts}  "
                      f"specificity={summary['specificity_score']}")

    if args.out:
        with open(args.out, "w", newline="", encoding="utf-8") as handle:
            rows = [{"rank": rank, **guide.as_row()} for rank, guide in enumerate(guides, 1)]
            columns = list(dict.fromkeys(REPORT_COLUMNS + list(rows[0].keys())))
            writer = csv.DictWriter(handle, fieldnames=columns, extrasaction="ignore")
            writer.writeheader()
            writer.writerows(rows)
        print(f"\nWrote {len(guides)} guides to {args.out}")

    return 0


def cmd_offtarget(args: argparse.Namespace) -> int:
    summaries = scan_offtargets(
        args.spacer,
        args.genome,
        seed_length=args.seed,
        max_mismatches=args.max_mismatches,
    )
    for spacer, summary in summaries.items():
        print(f"\n{spacer}  specificity={summary['specificity_score']}")
        if summary["truncated"]:
            print("  (hit list truncated; this guide is highly repetitive)")
        for hit in sorted(summary["hits"], key=lambda h: h.mismatches)[: args.show]:
            print(f"  {hit.mismatches} mm  chr{hit.chromosome}:{hit.position} "
                  f"({hit.strand})  {hit.sequence} {hit.pam}")
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="ricegrna",
        description="CRISPR/Cas9 sgRNA design for rice (Oryza sativa ssp. japonica, IRGSP-1.0).",
    )
    parser.add_argument("--version", action="version", version=f"ricegrna {__version__}")
    subparsers = parser.add_subparsers(dest="command", required=True)

    design = subparsers.add_parser("design", help="design sgRNAs against a rice gene")
    target = design.add_mutually_exclusive_group(required=True)
    target.add_argument("--gene", help="RAP-DB gene ID, e.g. Os03g0719800")
    target.add_argument("--fasta", help="FASTA file holding the target sequence")
    target.add_argument("--sequence", help="target sequence given directly")
    design.add_argument("--seq-type", choices=["cds", "genomic"], default="cds",
                        help="sequence to fetch for --gene (default: cds)")
    design.add_argument("--flank", type=int, default=0,
                        help="bp of flanking sequence with --seq-type genomic")
    design.add_argument("--coding", action="store_true",
                        help="treat a FASTA or literal sequence as a CDS")
    design.add_argument("--min-score", type=float, default=0.0, help="minimum score (0-100)")
    design.add_argument("--min-gc", type=float, default=20.0, help="minimum GC%% (default 20)")
    design.add_argument("--max-gc", type=float, default=85.0, help="maximum GC%% (default 85)")
    design.add_argument("--exclude-tttt", action="store_true",
                        help="drop guides containing TTTT outright")
    design.add_argument("--top", type=int, help="keep only this many best guides")
    design.add_argument("--show", type=int, default=15, help="rows to print (default 15)")
    design.add_argument("--out", help="write all guides to this CSV file")
    design.add_argument("--genome", help="IRGSP-1.0 FASTA for an off-target scan")
    design.add_argument("--offtarget-top", type=int, default=5,
                        help="how many top guides to scan (default 5)")
    design.add_argument("--seed", type=int, default=11, help="PAM-proximal seed length")
    design.add_argument("--max-mismatches", type=int, default=3, help="mismatch limit")
    design.set_defaults(func=cmd_design)

    offtarget = subparsers.add_parser("offtarget", help="scan a genome for guide off-targets")
    offtarget.add_argument("--spacer", action="append", required=True,
                           help="20 nt spacer; repeat for several guides")
    offtarget.add_argument("--genome", required=True, help="genome FASTA")
    offtarget.add_argument("--seed", type=int, default=11)
    offtarget.add_argument("--max-mismatches", type=int, default=3)
    offtarget.add_argument("--show", type=int, default=20)
    offtarget.set_defaults(func=cmd_offtarget)

    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        return args.func(args)
    except (ValueError, RuntimeError, OSError) as error:
        print(f"error: {error}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
