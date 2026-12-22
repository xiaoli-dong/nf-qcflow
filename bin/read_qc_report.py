#!/usr/bin/env python3

"""
read_qc_report.py

Combine input and qc-stage SeqKit summaries into a read QC report.

Input:
    --input   SeqKit summary TSV for the input reads
    --qc      SeqKit summary TSV for the qc reads
              (after trimming and/or dehosting, whichever ran)

Output:
    --output  Read QC report CSV (comma-separated)

Columns:
    sample
    platform
    read_type
    input_num_reads
    input_total_bases
    input_avg_len
    qc_num_reads
    qc_total_bases
    qc_avg_len
    qc_pct_of_input

Missing values:
    - Samples present in the input summary but absent from the qc summary
      (e.g. filtered out because they had zero reads after QC) are kept
      with qc counts = 0.
    - Any numeric field that cannot be parsed is written as an empty
      field (CSV missing-value convention).
"""

import argparse
import csv
import sys
from pathlib import Path


def parse_args():
    parser = argparse.ArgumentParser(
        description="Combine input and qc-stage SeqKit summaries into a read QC report."
    )
    parser.add_argument("--input", required=True, help="Input SeqKit summary TSV")
    parser.add_argument("--qc", required=True, help="QC-stage SeqKit summary TSV")
    parser.add_argument("-o", "--output", required=True, help="Output read QC report CSV")
    return parser.parse_args()


def detect_delimiter(path):
    with open(path, "r", newline="", encoding="utf-8-sig") as fh:
        first = fh.readline()
    return "\t" if "\t" in first else ","


def read_summary(path):
    delimiter = detect_delimiter(path)
    with open(path, "r", newline="", encoding="utf-8-sig") as fh:
        return list(csv.DictReader(fh, delimiter=delimiter))


def validate_unique_samples(rows, name):
    seen = set()
    for i, row in enumerate(rows, start=2):
        key = (row.get("sample", "").strip(), row.get("platform", "").strip())
        if key in seen:
            raise ValueError(
                f"Duplicate (sample, platform) in {name} summary: "
                f"sample={key[0]} platform={key[1]} (row {i})"
            )
        seen.add(key)


def to_int(v):
    try:
        return int(float(v))
    except (TypeError, ValueError):
        return None


def to_float(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def main():
    args = parse_args()

    input_rows = read_summary(args.input)
    qc_rows = read_summary(args.qc)

    validate_unique_samples(input_rows, "input")
    validate_unique_samples(qc_rows, "qc")

    # Index qc rows by (sample, platform)
    qc_by_key = {}
    for row in qc_rows:
        key = (row.get("sample", "").strip(), row.get("platform", "").strip())
        qc_by_key[key] = row

    # Build report rows from the input rows (input is the base)
    report_rows = []

    for inp in input_rows:
        sample = inp.get("sample", "").strip()
        platform = inp.get("platform", "").strip()
        read_type = inp.get("read_type", "").strip()

        input_num_reads = to_int(inp.get("num_reads"))
        input_total_bases = to_int(inp.get("total_bases"))
        input_avg_len = to_float(inp.get("avg_len"))

        qc = qc_by_key.get((sample, platform))

        if qc is not None:
            qc_num_reads = to_int(qc.get("num_reads"))
            qc_total_bases = to_int(qc.get("total_bases"))
            qc_avg_len = to_float(qc.get("avg_len"))
        else:
            # Sample filtered out at qc stage -> 0 reads
            qc_num_reads = 0
            qc_total_bases = 0
            qc_avg_len = 0.00

        # QC percentage of input
        if input_num_reads and input_num_reads > 0:
            qc_pct_of_input = round(qc_num_reads / input_num_reads * 100, 2)
        else:
            qc_pct_of_input = 0.00

        report_rows.append({
            "sample": sample,
            "platform": platform,
            "read_type": read_type,
            "input_num_reads": input_num_reads if input_num_reads is not None else "",
            "input_total_bases": input_total_bases if input_total_bases is not None else "",
            "input_avg_len": round(input_avg_len, 2) if input_avg_len is not None else "",
            "qc_num_reads": qc_num_reads,
            "qc_total_bases": qc_total_bases,
            "qc_avg_len": round(qc_avg_len, 2) if qc_avg_len is not None else "",
            "qc_pct_of_input": qc_pct_of_input,
        })

    # Sort by sample, then platform
    report_rows.sort(key=lambda r: (r["sample"], r["platform"]))

    fieldnames = [
        "sample",
        "platform",
        "read_type",
        "input_num_reads",
        "input_total_bases",
        "input_avg_len",
        "qc_num_reads",
        "qc_total_bases",
        "qc_avg_len",
        "qc_pct_of_input",
    ]

    out_path = Path(args.output)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    with out_path.open("w", newline="", encoding="utf-8") as out_fh:
        writer = csv.DictWriter(
            out_fh,
            fieldnames=fieldnames,
            delimiter=",",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(report_rows)

    print(
        f"Wrote {len(report_rows)} rows -> {args.output}",
        file=sys.stderr,
    )


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        sys.exit(1)
