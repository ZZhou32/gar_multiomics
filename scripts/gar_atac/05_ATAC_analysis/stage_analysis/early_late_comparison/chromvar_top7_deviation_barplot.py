#!/usr/bin/env python3
"""Plot top chromVAR motif mean raw deviation scores for three peak sets.

This script reads chromVAR deviation `.rds` objects for:
  - all stages
  - early_no_late
  - late_no_early

It extracts motif names and mean raw deviation scores, keeps the top N motifs from
each set, and writes a single figure with one bar-plot panel per peak set.

The script prefers extracting directly from the `.rds` files through Rscript so
it stays faithful to the source objects.
"""

from __future__ import annotations

import argparse
import csv
import os
import subprocess
import sys
import tempfile
import textwrap
from pathlib import Path

# Keep matplotlib writable on shared systems without a home config dir.
os.environ.setdefault("MPLCONFIGDIR", tempfile.mkdtemp(prefix="matplotlib-"))

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt


REPO_ROOT = Path(__file__).resolve().parents[5]

R_MODULE_PREFIX = (
    'module purge; '
    'module load GSL/2.7-GCC-12.3.0 R/4.3.2-gfbf-2023a; '
    'export R_LIBS_USER="$HOME/R/4.3-amr186-clean"; '
)

PEAK_SET_SPECS = [
    {
        "label": "all_stages",
        "display_label": "All Stages",
        "color": "#d7301f",
        "default_input": REPO_ROOT
        / "output/chromvar_peak_set_enrichment/chromVAR_deviations_all_stages.rds",
    },
    {
        "label": "early_no_late",
        "display_label": "All Early / No Late",
        "color": "#9ecae1",
        "default_input": REPO_ROOT
        / "output/chromvar_peak_set_enrichment/chromVAR_deviations_early_no_late.rds",
    },
    {
        "label": "late_no_early",
        "display_label": "All Late / No Early",
        "color": "#fdd0a2",
        "default_input": REPO_ROOT
        / "output/chromvar_peak_set_enrichment/chromVAR_deviations_late_no_early.rds",
    },
]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Plot the top chromVAR motifs by mean raw deviation for all stages, "
            "all early/no late, and all late/no early peak sets."
        )
    )
    parser.add_argument(
        "--all-stages-rds",
        default=str(PEAK_SET_SPECS[0]["default_input"]),
        help="Path to chromVAR_deviations_all_stages.rds",
    )
    parser.add_argument(
        "--early-no-late-rds",
        default=str(PEAK_SET_SPECS[1]["default_input"]),
        help="Path to chromVAR_deviations_early_no_late.rds",
    )
    parser.add_argument(
        "--late-no-early-rds",
        default=str(PEAK_SET_SPECS[2]["default_input"]),
        help="Path to chromVAR_deviations_late_no_early.rds",
    )
    parser.add_argument(
        "-n",
        "--top-n",
        type=int,
        default=7,
        help="Number of top motifs to show per peak set.",
    )
    parser.add_argument(
        "-o",
        "--output",
        default=str(
            REPO_ROOT
            / "output/chromvar_peak_set_enrichment/chromvar_top7_mean_raw_deviation_barplot.png"
        ),
        help="Output path for the combined bar plot.",
    )
    parser.add_argument(
        "--summary-output",
        default=str(
            REPO_ROOT
            / "output/chromvar_peak_set_enrichment/chromvar_top7_mean_raw_deviation_summary.tsv"
        ),
        help="Output TSV path for the motifs plotted.",
    )
    parser.add_argument(
        "--r-module-prefix",
        default=R_MODULE_PREFIX,
        help=(
            "Shell prefix used before Rscript for reading Bioconductor RDS files. "
            "Override this if your R/chromVAR environment is loaded differently."
        ),
    )
    return parser.parse_args()


def resolve_repo_path(path_str: str) -> Path:
    path = Path(path_str).expanduser()
    if path.is_absolute():
        return path

    cwd_candidate = Path.cwd() / path
    if cwd_candidate.exists():
        return cwd_candidate

    repo_candidate = REPO_ROOT / path
    if repo_candidate.exists():
        return repo_candidate

    return repo_candidate


def run_r_extraction(rds_path: Path, output_tsv: Path, r_module_prefix: str) -> None:
    r_code = """
args <- commandArgs(trailingOnly = TRUE)
input_rds <- args[1]
output_tsv <- args[2]

suppressPackageStartupMessages({
  library(chromVAR)
  library(SummarizedExperiment)
})

dev <- readRDS(input_rds)
dev_scores <- deviations(dev)

motif_meta <- as.data.frame(rowData(dev))
motif_meta$motif_id <- rownames(motif_meta)

if (!"name" %in% colnames(motif_meta)) {
  motif_meta$name <- motif_meta$motif_id
}

dev_df <- data.frame(
  motif_id = rownames(dev_scores),
  mean_deviation = rowMeans(dev_scores, na.rm = TRUE),
  stringsAsFactors = FALSE
)

dev_df$name <- motif_meta$name[match(dev_df$motif_id, motif_meta$motif_id)]
missing_name <- is.na(dev_df$name) | !nzchar(dev_df$name)
dev_df$name[missing_name] <- dev_df$motif_id[missing_name]

write.table(
  dev_df[, c("motif_id", "name", "mean_deviation")],
  file = output_tsv,
  sep = "\\t",
  row.names = FALSE,
  quote = FALSE
)
"""

    with tempfile.NamedTemporaryFile(
        mode="w",
        prefix="chromvar_extract_",
        suffix=".R",
        delete=False,
    ) as handle:
        handle.write(r_code)
        r_script_path = Path(handle.name)

    command = (
        f"{r_module_prefix} "
        f"Rscript --vanilla {shell_quote(r_script_path)} "
        f"{shell_quote(rds_path)} {shell_quote(output_tsv)}"
    )

    try:
        subprocess.run(
            ["/usr/bin/bash", "-lc", command],
            check=True,
            capture_output=True,
            text=True,
        )
    finally:
        r_script_path.unlink(missing_ok=True)


def shell_quote(path: Path) -> str:
    text = str(path)
    return "'" + text.replace("'", "'\"'\"'") + "'"


def read_tsv_records(path: Path) -> list[dict[str, str]]:
    with path.open("r", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return list(reader)


def load_mean_deviation_records(
    rds_path: Path,
    label: str,
    r_module_prefix: str,
) -> list[dict[str, str]]:
    if not rds_path.exists():
        raise FileNotFoundError(f"Input RDS does not exist: {rds_path}")

    with tempfile.TemporaryDirectory(prefix=f"chromvar_{label}_") as temp_dir:
        temp_tsv = Path(temp_dir) / f"{label}.tsv"
        try:
            run_r_extraction(rds_path, temp_tsv, r_module_prefix)
            return read_tsv_records(temp_tsv)
        except subprocess.CalledProcessError as exc:
            raise RuntimeError(
                f"Failed to extract raw motif deviations from {rds_path}.\n"
                f"R stderr:\n{exc.stderr}"
            ) from exc


def deduplicate_labels(records: list[dict[str, object]]) -> None:
    counts: dict[str, int] = {}
    for record in records:
        label = str(record["name"]).strip() or str(record["motif_id"])
        counts[label] = counts.get(label, 0) + 1

    for record in records:
        label = str(record["name"]).strip() or str(record["motif_id"])
        if counts[label] > 1:
            record["plot_label"] = f"{label}\n({record['motif_id']})"
        else:
            record["plot_label"] = label


def top_records(records: list[dict[str, str]], top_n: int) -> list[dict[str, object]]:
    parsed: list[dict[str, object]] = []
    for record in records:
        motif_id = str(record.get("motif_id", "")).strip()
        name = str(record.get("name", "")).strip() or motif_id
        mean_deviation = float(record["mean_deviation"])
        parsed.append(
            {
                "motif_id": motif_id,
                "name": name,
                "mean_deviation": mean_deviation,
            }
        )

    parsed.sort(key=lambda item: item["mean_deviation"], reverse=True)
    top = parsed[:top_n]
    deduplicate_labels(top)
    for rank, record in enumerate(top, start=1):
        record["rank"] = rank
    return top


def wrapped_label(text: str, width: int = 12) -> str:
    pieces = [textwrap.fill(part, width=width) for part in str(text).split("\n")]
    return "\n".join(pieces)


def plot_top_motifs(
    peak_set_records: list[dict[str, object]],
    output_path: Path,
    top_n: int,
) -> None:
    fig, axes = plt.subplots(
        1,
        len(peak_set_records),
        figsize=(5.2 * len(peak_set_records), 6.8),
        sharey=True,
        constrained_layout=True,
    )

    if len(peak_set_records) == 1:
        axes = [axes]

    max_value = max(
        max(record["mean_deviation"] for record in peak_set["records"])
        for peak_set in peak_set_records
    )
    y_limit = max_value * 1.18 if max_value > 0 else 1

    for ax, peak_set in zip(axes, peak_set_records):
        labels = [wrapped_label(record["plot_label"]) for record in peak_set["records"]]
        values = [record["mean_deviation"] for record in peak_set["records"]]
        x_positions = list(range(len(values)))

        ax.bar(
            x_positions,
            values,
            color=peak_set["color"],
            width=0.72,
        )
        ax.set_title(peak_set["display_label"], fontsize=12)
        ax.set_xticks(x_positions)
        ax.set_xticklabels(labels, rotation=40, ha="right", fontsize=9)
        ax.set_xlabel("Motif")
        ax.set_ylim(0, y_limit)
        ax.grid(axis="y", color="#E8E8E8", linewidth=0.8)
        ax.set_axisbelow(True)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

        for idx, value in enumerate(values):
            ax.text(
                idx,
                value + y_limit * 0.015,
                f"{value:.2f}",
                ha="center",
                va="bottom",
                fontsize=8,
            )

    axes[0].set_ylabel("Mean deviation")
    fig.suptitle(f"Top {top_n} chromVAR motifs by mean raw deviation", fontsize=14)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def write_summary_tsv(peak_set_records: list[dict[str, object]], output_path: Path) -> None:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "peak_set",
        "peak_set_label",
        "rank",
        "motif_id",
        "name",
        "mean_deviation",
    ]
    with output_path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for peak_set in peak_set_records:
            for record in peak_set["records"]:
                writer.writerow(
                    {
                        "peak_set": peak_set["label"],
                        "peak_set_label": peak_set["display_label"],
                        "rank": record["rank"],
                        "motif_id": record["motif_id"],
                        "name": record["name"],
                        "mean_deviation": f"{record['mean_deviation']:.6f}",
                    }
                )


def main() -> None:
    args = parse_args()

    input_paths = {
        "all_stages": resolve_repo_path(args.all_stages_rds),
        "early_no_late": resolve_repo_path(args.early_no_late_rds),
        "late_no_early": resolve_repo_path(args.late_no_early_rds),
    }
    output_path = resolve_repo_path(args.output)
    summary_output_path = resolve_repo_path(args.summary_output)

    if args.top_n <= 0:
        raise ValueError("--top-n must be greater than 0.")

    peak_set_records: list[dict[str, object]] = []
    for spec in PEAK_SET_SPECS:
        records = load_mean_deviation_records(
            input_paths[spec["label"]],
            spec["label"],
            args.r_module_prefix,
        )
        top = top_records(records, args.top_n)
        peak_set_records.append(
            {
                "label": spec["label"],
                "display_label": spec["display_label"],
                "color": spec["color"],
                "records": top,
            }
        )

    plot_top_motifs(peak_set_records, output_path, args.top_n)
    write_summary_tsv(peak_set_records, summary_output_path)

    print(f"[DONE] Saved bar plot: {output_path}")
    print(f"[DONE] Saved summary table: {summary_output_path}")


if __name__ == "__main__":
    main()
