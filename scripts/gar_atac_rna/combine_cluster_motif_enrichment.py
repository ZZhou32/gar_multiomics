#!/usr/bin/env python3
"""Combine per-cluster motif enrichment CSVs into one table.

This script scans cluster directories under:
Gar_ATAC_RNA_correlation/analysis/cluster_mean_profile_workflow

It looks for:
motif_step1_chromvar_step2_enrichment_combined_all.csv

For each matching file, it appends rows to one output CSV while adding:
- cluster_number (e.g., cluster_01)
- cluster_name   (e.g., st_31_32_A)
"""

from __future__ import annotations

import argparse
import csv
import re
from pathlib import Path


DEFAULT_BASE_DIR = Path(
    "Gar_ATAC_RNA_correlation/analysis/cluster_mean_profile_workflow"
)
TARGET_FILENAME = "motif_step1_chromvar_step2_enrichment_combined_all.csv"
DEFAULT_OUTPUT_NAME = "whole_cluster_combined.csv"
CLUSTER_DIR_PATTERN = re.compile(r"^(cluster_\d+)_(.+)$")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Combine motif_step1_chromvar_step2_enrichment_combined_all.csv "
            "files from all cluster folders into one CSV with cluster metadata."
        )
    )
    parser.add_argument(
        "--base-dir",
        type=Path,
        default=DEFAULT_BASE_DIR,
        help="Directory containing cluster_* subfolders.",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=None,
        help=(
            "Output CSV path. Defaults to <base-dir>/whole_cluster_combined.csv."
        ),
    )
    return parser.parse_args()


def extract_cluster_fields(folder_name: str) -> tuple[str, str]:
    match = CLUSTER_DIR_PATTERN.match(folder_name)
    if not match:
        raise ValueError(
            f"Folder name does not match expected pattern: {folder_name}"
        )
    return match.group(1), match.group(2)


def gather_rows(base_dir: Path) -> tuple[list[dict[str, str]], list[str], int]:
    rows: list[dict[str, str]] = []
    all_columns: list[str] = []
    column_set: set[str] = set()
    files_used = 0

    for cluster_dir in sorted(p for p in base_dir.iterdir() if p.is_dir()):
        input_csv = cluster_dir / TARGET_FILENAME
        if not input_csv.exists():
            continue

        cluster_number, cluster_name = extract_cluster_fields(cluster_dir.name)
        with input_csv.open("r", newline="") as handle:
            reader = csv.DictReader(handle)
            if reader.fieldnames is None:
                continue

            for field in reader.fieldnames:
                if field not in column_set:
                    column_set.add(field)
                    all_columns.append(field)

            for row in reader:
                row_out = dict(row)
                row_out["cluster_number"] = cluster_number
                row_out["cluster_name"] = cluster_name
                rows.append(row_out)

        files_used += 1

    return rows, all_columns, files_used


def write_output(
    output_csv: Path, rows: list[dict[str, str]], source_columns: list[str]
) -> None:
    output_csv.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = ["cluster_number", "cluster_name"] + source_columns
    with output_csv.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def main() -> None:
    args = parse_args()
    base_dir = args.base_dir.resolve()
    output_csv = (
        args.output.resolve()
        if args.output is not None
        else (base_dir / DEFAULT_OUTPUT_NAME).resolve()
    )

    if not base_dir.exists():
        raise FileNotFoundError(f"Base directory does not exist: {base_dir}")
    if not base_dir.is_dir():
        raise NotADirectoryError(f"Base path is not a directory: {base_dir}")

    rows, source_columns, files_used = gather_rows(base_dir)
    if files_used == 0:
        raise FileNotFoundError(
            f"No {TARGET_FILENAME} files were found under {base_dir}"
        )

    write_output(output_csv, rows, source_columns)
    print(
        f"Wrote {len(rows)} rows from {files_used} files to {output_csv}"
    )


if __name__ == "__main__":
    main()
