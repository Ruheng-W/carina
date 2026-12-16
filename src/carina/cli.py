"""Command-line interface for CARINA."""

from __future__ import annotations

import argparse
import json
import sys

from carina import __version__
from carina.assembler import assemble


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="carina",
        description="CARINA: Zero-tuning, haplotype-resolved de novo genome assembler.",
    )
    parser.add_argument("--version", action="version", version=f"carina {__version__}")
    sub = parser.add_subparsers(dest="command", required=True)

    p_asm = sub.add_parser("assemble", help="Run zero-tuning de novo genome assembly.")
    p_asm.add_argument("-1", "--reads", required=True, help="Input FASTQ/FASTA (.gz supported).")
    p_asm.add_argument("-2", "--reads2", default=None, help="Optional paired-end R2 FASTQ/FASTA.")
    p_asm.add_argument("-o", "--out", required=True, help="Output phased contigs FASTA path.")
    p_asm.add_argument("--gfa", default=None, help="Optional output GFA v1.0 assembly graph path.")
    p_asm.add_argument("--stats", default=None, help="Optional output JSON telemetry path.")
    p_asm.add_argument("-t", "--threads", type=int, default=None, help="OpenMP CPU thread count.")

    args = parser.parse_args(argv)
    if args.command == "assemble":
        res = assemble(
            reads=args.reads,
            reads2=args.reads2,
            out_fasta=args.out,
            out_gfa=args.gfa,
            out_stats=args.stats,
            threads=args.threads,
        )
        print(
            json.dumps(
                {
                    "fasta": str(res.fasta_path),
                    "gfa": str(res.gfa_path) if res.gfa_path else None,
                    "n_contigs": res.n_contigs,
                    "total_bp": res.total_bp,
                    "n50": res.n50,
                    "n_circular": res.n_circular,
                    "regimes_detected": res.regimes_detected,
                    "mode": res.mode,
                    "elapsed_s": res.elapsed_s,
                },
                indent=2,
            )
        )
        return 0
    return 1


if __name__ == "__main__":
    sys.exit(main())
