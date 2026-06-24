from __future__ import annotations

import argparse
import sys

from vinspect.facade import load


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="vinspect")
    parser.add_argument("--vcf", required=True)
    parser.add_argument("--samples", required=True)
    parser.add_argument("--regenie-annot", required=True)
    parser.add_argument("--regenie-sets", required=True)
    parser.add_argument("--regenie-masks", required=True)
    parser.add_argument("--build", default="max")
    parser.add_argument("--aaf", type=float, action="append", default=[])

    subparsers = parser.add_subparsers(dest="command", required=True)
    gene = subparsers.add_parser("gene")
    gene.add_argument("gene")
    gene.add_argument("--stat", required=True)
    gene.add_argument("--mask")
    gene.add_argument("--by")

    region = subparsers.add_parser("region")
    region.add_argument("region")
    region.add_argument("--stat", required=True)
    region.add_argument("--mask")
    region.add_argument("--by")
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    inspector = load(
        vcf=args.vcf,
        samples=args.samples,
        regenie=(args.regenie_annot, args.regenie_sets, args.regenie_masks),
        aaf_bins=args.aaf,
        build=args.build,
    )

    if args.command == "gene":
        block = inspector.gene(args.gene)
    else:
        block = inspector.region(args.region)

    stat = getattr(block, args.stat)
    by = args.by.split(",") if args.by else None
    frame = stat(mask=args.mask, by=by) if args.mask else stat(by=by)
    frame.to_csv(sys.stdout, sep="\t", index=False)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
