#!/usr/bin/env python3
"""Summarize module target-gene TPMs across stages for a chosen TimeReg stage.

Given a stage such as ``24-25``, this script finds all matching
``*_module*_Target.txt`` files in the TimeReg output directory, extracts the
target genes for each module, and summarizes their TPM values across all stages
from the gar stage TPM matrix.
"""

from __future__ import annotations

import argparse
import csv
import math
import os
import re
import statistics
import tempfile
from pathlib import Path


PROJECT_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_TIMEREG_OUTPUT = PROJECT_ROOT / "GAR_TimeReg" / "output"
DEFAULT_TPM_CSV = PROJECT_ROOT / "GAR_RNA_analysis" / "data" / "gar_stage_gene_TPM.csv"
DEFAULT_OUTPUT_DIR = PROJECT_ROOT / "GAR_TimeReg" / "output" / "module_target_tpm_plots"
MODULE_COLORS = {
    1: "#0072B2",
    2: "#009E73",
    3: "#FF7A00",
    4: "#CC79A7",
    5: "#56B4E9",
    6: "#000000",
}
FALLBACK_COLORS = [
    "#0072B2",
    "#009E73",
    "#FF7A00",
    "#CC79A7",
    "#56B4E9",
    "#000000",
    "#D55E00",
]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "stage",
        help="Stage to analyze, for example 24-25 or st_24_25.",
    )
    parser.add_argument(
        "--timereg-output",
        type=Path,
        default=DEFAULT_TIMEREG_OUTPUT,
        help=f"Directory containing TimeReg output files. Default: {DEFAULT_TIMEREG_OUTPUT}",
    )
    parser.add_argument(
        "--tpm-csv",
        type=Path,
        default=DEFAULT_TPM_CSV,
        help=f"CSV with per-stage TPM values. Default: {DEFAULT_TPM_CSV}",
    )
    parser.add_argument(
        "--outdir",
        type=Path,
        default=DEFAULT_OUTPUT_DIR,
        help=f"Output directory for summary tables and plots. Default: {DEFAULT_OUTPUT_DIR}",
    )
    return parser.parse_args()


def normalize_stage_label(stage: str) -> str:
    cleaned = stage.strip()
    if cleaned.startswith("st_"):
        cleaned = cleaned[3:]
    cleaned = cleaned.replace("_", "-")
    if not re.fullmatch(r"\d{2}-\d{2}", cleaned):
        raise SystemExit(
            f"Unsupported stage format: {stage!r}. Use values like '24-25' or 'st_24_25'."
        )
    return cleaned


def stage_label_to_column(stage_label: str) -> str:
    return f"st_{stage_label.replace('-', '_')}"


def discover_target_files(output_dir: Path, stage_label: str) -> list[tuple[int, Path]]:
    matches: list[tuple[int, Path]] = []
    pattern = re.compile(rf"_{re.escape(stage_label)}_module(\d+)_Target\.txt$")
    for path in output_dir.glob(f"*_{stage_label}_module*_Target.txt"):
        match = pattern.search(path.name)
        if match:
            matches.append((int(match.group(1)), path))
    return sorted(matches, key=lambda item: item[0])


def read_target_genes(path: Path) -> list[str]:
    genes: list[str] = []
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames or "Symbol" not in reader.fieldnames:
            raise SystemExit(f"Expected a tab-delimited file with a 'Symbol' column: {path}")
        for row in reader:
            gene = (row.get("Symbol") or "").strip()
            if gene:
                genes.append(gene)
    deduped = sorted(set(genes))
    return deduped


def read_tpm_table(path: Path) -> tuple[list[str], dict[str, dict[str, float]]]:
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle)
        if not reader.fieldnames or "gene_id" not in reader.fieldnames:
            raise SystemExit(f"Expected a CSV with a 'gene_id' column: {path}")

        stage_columns = [col for col in reader.fieldnames if col.startswith("st_")]
        if not stage_columns:
            raise SystemExit(f"No stage columns beginning with 'st_' were found in {path}")

        tpm_by_gene: dict[str, dict[str, float]] = {}
        for row in reader:
            gene = (row.get("gene_id") or "").strip()
            if not gene:
                continue

            gene_tpms: dict[str, float] = {}
            for stage_col in stage_columns:
                value = (row.get(stage_col) or "").strip()
                if not value:
                    gene_tpms[stage_col] = math.nan
                    continue
                try:
                    gene_tpms[stage_col] = float(value)
                except ValueError:
                    gene_tpms[stage_col] = math.nan
            tpm_by_gene[gene] = gene_tpms

    return stage_columns, tpm_by_gene


def summarize_module_tpms(
    genes: list[str],
    tpm_by_gene: dict[str, dict[str, float]],
    stage_columns: list[str],
) -> tuple[list[str], list[str], dict[str, tuple[float, float, int]]]:
    matched_genes = [gene for gene in genes if gene in tpm_by_gene]
    missing_genes = sorted(set(genes) - set(matched_genes))
    stage_stats: dict[str, tuple[float, float, int]] = {}

    for stage_col in stage_columns:
        values = [
            tpm_by_gene[gene][stage_col]
            for gene in matched_genes
            if not math.isnan(tpm_by_gene[gene][stage_col])
        ]
        if not values:
            stage_stats[stage_col] = (math.nan, math.nan, 0)
            continue
        mean_value = statistics.fmean(values)
        sd_value = statistics.pstdev(values) if len(values) > 1 else 0.0
        stage_stats[stage_col] = (mean_value, sd_value, len(values))

    return matched_genes, missing_genes, stage_stats


def write_stage_stats_csv(
    out_csv: Path,
    stage_columns: list[str],
    module_summaries: list[dict[str, object]],
) -> None:
    fieldnames = [
        "input_stage",
        "module",
        "target_gene_count",
        "matched_gene_count",
        "missing_gene_count",
        "stage",
        "mean_tpm",
        "n_values",
    ]
    with out_csv.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for summary in module_summaries:
            for stage_col in stage_columns:
                mean_value, sd_value, n_values = summary["stage_stats"][stage_col]
                writer.writerow(
                    {
                        "input_stage": summary["input_stage"],
                        "module": summary["module"],
                        "target_gene_count": summary["target_gene_count"],
                        "matched_gene_count": len(summary["matched_genes"]),
                        "missing_gene_count": len(summary["missing_genes"]),
                        "stage": stage_col,
                        "mean_tpm": mean_value,
                        "n_values": n_values,
                    }
                )


def write_module_gene_summary_csv(
    out_csv: Path,
    module_summaries: list[dict[str, object]],
) -> None:
    fieldnames = [
        "input_stage",
        "module",
        "target_gene_count",
        "matched_gene_count",
        "missing_gene_count",
        "target_file",
        "matched_genes",
        "missing_genes",
    ]
    with out_csv.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for summary in module_summaries:
            writer.writerow(
                {
                    "input_stage": summary["input_stage"],
                    "module": summary["module"],
                    "target_gene_count": summary["target_gene_count"],
                    "matched_gene_count": len(summary["matched_genes"]),
                    "missing_gene_count": len(summary["missing_genes"]),
                    "target_file": summary["target_file"],
                    "matched_genes": ";".join(summary["matched_genes"]),
                    "missing_genes": ";".join(summary["missing_genes"]),
                }
            )


def configure_matplotlib() -> None:
    mpl_config_dir = Path(tempfile.gettempdir()) / "matplotlib-cache"
    mpl_config_dir.mkdir(parents=True, exist_ok=True)
    os.environ.setdefault("MPLCONFIGDIR", str(mpl_config_dir))


def plot_module_profiles(
    out_png: Path,
    stage_columns: list[str],
    module_summaries: list[dict[str, object]],
) -> None:
    configure_matplotlib()
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    x_positions = list(range(len(stage_columns)))
    x_labels = [col.replace("st_", "").replace("_", "-") for col in stage_columns]

    fig, ax = plt.subplots(figsize=(10, 6))
    for idx, summary in enumerate(module_summaries):
        means = [summary["stage_stats"][stage_col][0] for stage_col in stage_columns]
        module_number = int(summary["module"])
        color = MODULE_COLORS.get(module_number, FALLBACK_COLORS[idx % len(FALLBACK_COLORS)])
        label = f"module{summary['module']} (n={len(summary['matched_genes'])})"

        ax.plot(x_positions, means, marker="o", linewidth=2, color=color, label=label)

    ax.set_xticks(x_positions)
    ax.set_xticklabels(x_labels, rotation=45, ha="right")
    ax.set_xlabel("Stage")
    ax.set_ylabel("Mean TPM")
    ax.set_title(f"Target-gene TPM profiles for TimeReg stage {module_summaries[0]['input_stage']}")
    ax.set_yscale("log")
    ax.legend(frameon=False, fontsize=9)
    ax.grid(True, axis="y", alpha=0.25)
    fig.tight_layout()
    fig.savefig(out_png, dpi=300)
    plt.close(fig)


def print_stage_summary(
    requested_stage_col: str,
    module_summaries: list[dict[str, object]],
) -> None:
    print(f"module\tmatched_genes\tmissing_genes\tmean_tpm\tstage({requested_stage_col})")
    for summary in module_summaries:
        mean_value, _, _ = summary["stage_stats"][requested_stage_col]
        print(
            f"module{summary['module']}\t{len(summary['matched_genes'])}"
            f"\t{len(summary['missing_genes'])}\t{mean_value:.6f}"
            f"\t{requested_stage_col}"
        )


def main() -> int:
    args = parse_args()
    stage_label = normalize_stage_label(args.stage)
    stage_column = stage_label_to_column(stage_label)

    target_files = discover_target_files(args.timereg_output, stage_label)
    if not target_files:
        raise SystemExit(
            f"No target files were found for stage {stage_label} in {args.timereg_output}"
        )

    stage_columns, tpm_by_gene = read_tpm_table(args.tpm_csv)
    if stage_column not in stage_columns:
        raise SystemExit(
            f"Requested stage column {stage_column} was not found in TPM table {args.tpm_csv}"
        )

    module_summaries: list[dict[str, object]] = []
    for module_number, target_file in target_files:
        genes = read_target_genes(target_file)
        matched_genes, missing_genes, stage_stats = summarize_module_tpms(
            genes=genes,
            tpm_by_gene=tpm_by_gene,
            stage_columns=stage_columns,
        )
        module_summaries.append(
            {
                "input_stage": stage_label,
                "module": module_number,
                "target_gene_count": len(genes),
                "matched_genes": matched_genes,
                "missing_genes": missing_genes,
                "stage_stats": stage_stats,
                "target_file": str(target_file),
            }
        )

    args.outdir.mkdir(parents=True, exist_ok=True)
    base_name = f"gar_whole_embryo_{stage_label}_module_target_tpm_by_stage"
    out_csv = args.outdir / f"{base_name}.csv"
    out_gene_csv = args.outdir / f"{base_name}.module_genes.csv"
    out_png = args.outdir / f"{base_name}.png"

    write_stage_stats_csv(out_csv, stage_columns, module_summaries)
    write_module_gene_summary_csv(out_gene_csv, module_summaries)
    plot_module_profiles(out_png, stage_columns, module_summaries)
    print_stage_summary(stage_column, module_summaries)
    print(f"\nWrote summary table: {out_csv}")
    print(f"Wrote module gene table: {out_gene_csv}")
    print(f"Wrote plot: {out_png}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
