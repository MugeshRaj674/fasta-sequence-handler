#!/usr/bin/env python3
"""Parse any FASTA file and report sequence length, GC content, and nucleotide composition."""

import argparse
import csv
import sys
from collections import Counter
from pathlib import Path
from typing import Dict, Iterator, List, Tuple


def parse_fasta(filepath: Path) -> Iterator[Tuple[str, str, str]]:
    """Yield (seq_id, description, sequence) tuples from a standard FASTA file."""
    seq_id = None
    description = ""
    chunks: List[str] = []

    with filepath.open("r", encoding="utf-8") as handle:
        for line_num, raw_line in enumerate(handle, start=1):
            line = raw_line.strip()
            if not line:
                continue

            if line.startswith(">"):
                if seq_id is not None:
                    yield seq_id, description, "".join(chunks)

                header = line[1:].strip()
                if not header:
                    raise ValueError(f"Empty FASTA header at line {line_num}.")

                parts = header.split(maxsplit=1)
                seq_id = parts[0]
                description = parts[1] if len(parts) > 1 else ""
                chunks = []
            else:
                if seq_id is None:
                    raise ValueError(
                        f"Invalid FASTA format at line {line_num}: sequence data before first '>' header."
                    )
                chunks.append("".join(line.split()).upper())

    if seq_id is not None:
        yield seq_id, description, "".join(chunks)


def analyze_sequence(seq_id: str, description: str, seq: str) -> Dict[str, object]:
    """Compute length, GC content, and nucleotide composition for one sequence."""
    counts = Counter(seq)
    length = len(seq)

    count_a = counts.get("A", 0)
    count_t = counts.get("T", 0)
    count_u = counts.get("U", 0)
    count_g = counts.get("G", 0)
    count_c = counts.get("C", 0)

    canonical = count_a + count_t + count_u + count_g + count_c
    count_other = length - canonical

    gc_percent = ((count_g + count_c) / canonical * 100.0) if canonical > 0 else 0.0
    pct = lambda n: (n / length * 100.0) if length > 0 else 0.0

    return {
        "seq_id": seq_id,
        "description": description,
        "length": length,
        "gc_percent": round(gc_percent, 2),
        "count_A": count_a,
        "pct_A": round(pct(count_a), 2),
        "count_T": count_t,
        "pct_T": round(pct(count_t), 2),
        "count_U": count_u,
        "pct_U": round(pct(count_u), 2),
        "count_G": count_g,
        "pct_G": round(pct(count_g), 2),
        "count_C": count_c,
        "pct_C": round(pct(count_c), 2),
        "count_other": count_other,
        "pct_other": round(pct(count_other), 2),
    }


def format_report(results: List[Dict[str, object]], source_file: Path) -> str:
    """Build a human-readable plain-text summary report."""
    lines = [
        f"FASTA Sequence Summary Report — {source_file.name}",
        "=" * 94,
        f"{'Sequence ID':<20} {'Length':>8} {'GC%':>7} {'A (cnt/%)':>13} {'T/U (cnt/%)':>13} "
        f"{'G (cnt/%)':>13} {'C (cnt/%)':>13} {'Other':>6}",
        "-" * 94,
    ]

    for r in results:
        tu_count = int(r["count_T"]) + int(r["count_U"])
        tu_pct = float(r["pct_T"]) + float(r["pct_U"])
        lines.append(
            f"{str(r['seq_id'])[:20]:<20} "
            f"{int(r['length']):>8} "
            f"{float(r['gc_percent']):>6.2f}% "
            f"{int(r['count_A']):>5} ({float(r['pct_A']):>5.1f}%) "
            f"{tu_count:>5} ({tu_pct:>5.1f}%) "
            f"{int(r['count_G']):>5} ({float(r['pct_G']):>5.1f}%) "
            f"{int(r['count_C']):>5} ({float(r['pct_C']):>5.1f}%) "
            f"{int(r['count_other']):>6}"
        )

    lengths = [int(r["length"]) for r in results]
    total_len = sum(lengths)
    tot_a = sum(int(r["count_A"]) for r in results)
    tot_tu = sum(int(r["count_T"]) + int(r["count_U"]) for r in results)
    tot_g = sum(int(r["count_G"]) for r in results)
    tot_c = sum(int(r["count_C"]) for r in results)
    tot_other = sum(int(r["count_other"]) for r in results)
    tot_canonical = tot_a + tot_tu + tot_g + tot_c
    overall_gc = ((tot_g + tot_c) / tot_canonical * 100.0) if tot_canonical > 0 else 0.0

    lines.extend(
        [
            "-" * 94,
            f"Total sequences : {len(results)}",
            f"Total length    : {total_len:,} bp",
            f"Min / Mean / Max: {min(lengths):,} / {total_len / len(results):,.1f} / {max(lengths):,} bp",
            f"Overall GC%     : {overall_gc:.2f}% (computed over canonical A/T/U/G/C bases)",
            f"Overall counts  : A={tot_a:,}, T/U={tot_tu:,}, G={tot_g:,}, C={tot_c:,}, Other/N={tot_other:,}",
        ]
    )
    return "\n".join(lines)


def write_csv(results: List[Dict[str, object]], csv_path: Path) -> None:
    """Save per-sequence statistics to a CSV file."""
    csv_path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = list(results[0].keys())
    with csv_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(results)


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Parse any FASTA file and report sequence length, GC content, and nucleotide composition."
    )
    parser.add_argument("fasta_file", type=Path, help="Path to input FASTA file (.fa, .fasta, .fna)")
    parser.add_argument("--out", type=Path, default=None, help="Optional path to save text report")
    parser.add_argument("--csv", type=Path, default=None, help="Optional path to save CSV table")
    args = parser.parse_args()

    if not args.fasta_file.is_file():
        print(f"Error: File not found: {args.fasta_file}", file=sys.stderr)
        return 1

    try:
        records = list(parse_fasta(args.fasta_file))
    except ValueError as err:
        print(f"Error: {err}", file=sys.stderr)
        return 1

    if not records:
        print(f"Error: No FASTA sequences found in {args.fasta_file}", file=sys.stderr)
        return 1

    results = [analyze_sequence(sid, desc, seq) for sid, desc, seq in records]
    report = format_report(results, args.fasta_file)
    print(report)

    if args.out:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(report + "\n", encoding="utf-8")

    if args.csv:
        write_csv(results, args.csv)

    return 0


if __name__ == "__main__":
    sys.exit(main())
