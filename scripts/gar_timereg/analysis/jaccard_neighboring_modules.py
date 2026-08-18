#!/usr/bin/env python3
"""Compute Jaccard similarity between TimeReg modules in neighboring stages.

The script reads `*_module*_Target.txt` files from a TimeReg output directory,
builds a gene set for each module from the `Symbol` column, and computes
Jaccard similarity for every module pair between adjacent stages.

It can also draw a stage-by-stage module similarity figure similar to the
example shared by the user, where edge thickness reflects Jaccard similarity.
"""

# python3 scripts/gar_timereg/analysis/jaccard_neighboring_modules.py \
#  /mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_TimeReg/output \
#   --sample-order-file GAR_TimeReg/TimeReg/input_gar_timereg/sample_trs_info_gar.txt \
#   --strip-prefix gar_whole_embryo_ \
#   --output-tsv GAR_TimeReg/output/neighbor_module_jaccard.tsv \
#   --plot GAR_TimeReg/output/neighbor_module_jaccard.png 

from __future__ import annotations

import argparse
import csv
import math
import re
from collections import defaultdict
from pathlib import Path
from typing import Iterable


MODULE_TARGET_RE = re.compile(r"^(?P<sample>.+)_module(?P<module>\d+)_Target\.txt$")
DEFAULT_COLORS = [
    "#fb9a99",
    "#fdd190",
    "#7cc38f",
    "#7ab0dd",
    "#b39ddb",
    "#80cbc4",
    "#ffcc80",
    "#90caf9",
    "#ce93d8",
    "#a5d6a7",
]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "output_dir",
        help="TimeReg output directory containing *_module*_Target.txt files",
    )
    parser.add_argument(
        "--sample-order-file",
        help=(
            "Optional file defining sample order. Supports one sample per line or "
            "TimeReg sample-info files where the first column is the sample name."
        ),
    )
    parser.add_argument(
        "--output-tsv",
        help=(
            "Output TSV path for neighboring-stage Jaccard scores. "
            "Default: <output_dir>/neighbor_module_jaccard.tsv"
        ),
    )
    parser.add_argument(
        "--plot",
        help="Optional path for a PNG/PDF similarity figure",
    )
    parser.add_argument(
        "--top-n",
        type=int,
        default=1000,
        help="Keep only the top N genes from each module target table after filtering",
    )
    parser.add_argument(
        "--min-specificity",
        type=float,
        default=None,
        help="Keep only genes with Specifcity_score >= this value",
    )
    parser.add_argument(
        "--max-pvalue",
        type=float,
        default=None,
        help="Keep only genes with P-value <= this value",
    )
    parser.add_argument(
        "--strip-prefix",
        default="",
        help="Remove this prefix from stage labels in the plot",
    )
    parser.add_argument(
        "--label-threshold",
        type=float,
        default=0.25,
        help="Only label highlighted edges with Jaccard >= this value in the plot",
    )
    return parser.parse_args()


def natural_sort_key(text: str) -> tuple[object, ...]:
    parts = re.split(r"(\d+)", text)
    key: list[object] = []
    for part in parts:
        if part.isdigit():
            key.append(int(part))
        else:
            key.append(part)
    return tuple(key)


def read_sample_order(path: Path) -> list[str]:
    order: list[str] = []
    with path.open() as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            order.append(line.split()[0])
    return order


def discover_modules(output_dir: Path) -> dict[str, dict[int, Path]]:
    sample_to_modules: dict[str, dict[int, Path]] = defaultdict(dict)
    for path in output_dir.glob("*_module*_Target.txt"):
        match = MODULE_TARGET_RE.match(path.name)
        if not match:
            continue
        sample = match.group("sample")
        module = int(match.group("module"))
        sample_to_modules[sample][module] = path
    return dict(sample_to_modules)


def infer_sample_order(
    sample_to_modules: dict[str, dict[int, Path]],
    sample_order_file: Path | None,
) -> list[str]:
    discovered = set(sample_to_modules)
    if sample_order_file is not None:
        ordered = [sample for sample in read_sample_order(sample_order_file) if sample in discovered]
        missing = sorted(discovered - set(ordered), key=natural_sort_key)
        return ordered + missing
    return sorted(discovered, key=natural_sort_key)


def parse_float(value: str | None) -> float | None:
    if value is None or value == "":
        return None
    return float(value)


def read_module_gene_set(
    path: Path,
    top_n: int | None,
    min_specificity: float | None,
    max_pvalue: float | None,
) -> set[str]:
    genes: list[str] = []
    with path.open() as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            gene = (row.get("Symbol") or "").strip()
            if not gene:
                continue
            specificity = parse_float(row.get("Specifcity_score"))
            pvalue = parse_float(row.get("P-value"))
            if min_specificity is not None and (specificity is None or specificity < min_specificity):
                continue
            if max_pvalue is not None and (pvalue is None or pvalue > max_pvalue):
                continue
            genes.append(gene)
            if top_n is not None and len(genes) >= top_n:
                break
    return set(genes)


def jaccard(set_a: set[str], set_b: set[str]) -> tuple[int, int, float]:
    union = set_a | set_b
    intersection = set_a & set_b
    if not union:
        return 0, 0, 0.0
    return len(intersection), len(union), len(intersection) / len(union)


def shorten_stage_name(sample: str, strip_prefix: str) -> str:
    if strip_prefix and sample.startswith(strip_prefix):
        return sample[len(strip_prefix) :]
    return sample


def compute_neighbor_scores(
    sample_order: list[str],
    sample_to_modules: dict[str, dict[int, Path]],
    top_n: int | None,
    min_specificity: float | None,
    max_pvalue: float | None,
) -> tuple[list[dict[str, object]], dict[tuple[str, int], set[str]]]:
    gene_sets: dict[tuple[str, int], set[str]] = {}
    rows: list[dict[str, object]] = []

    for sample in sample_order:
        for module, path in sample_to_modules[sample].items():
            gene_sets[(sample, module)] = read_module_gene_set(
                path=path,
                top_n=top_n,
                min_specificity=min_specificity,
                max_pvalue=max_pvalue,
            )

    for idx in range(len(sample_order) - 1):
        stage_a = sample_order[idx]
        stage_b = sample_order[idx + 1]
        modules_a = sorted(sample_to_modules[stage_a], key=int)
        modules_b = sorted(sample_to_modules[stage_b], key=int)
        for module_a in modules_a:
            genes_a = gene_sets[(stage_a, module_a)]
            for module_b in modules_b:
                genes_b = gene_sets[(stage_b, module_b)]
                shared, union, score = jaccard(genes_a, genes_b)
                rows.append(
                    {
                        "stage_a": stage_a,
                        "module_a": module_a,
                        "stage_b": stage_b,
                        "module_b": module_b,
                        "genes_a": len(genes_a),
                        "genes_b": len(genes_b),
                        "shared_genes": shared,
                        "union_genes": union,
                        "jaccard": score,
                    }
                )

    annotate_best_edges(rows)
    return rows, gene_sets


def annotate_best_edges(rows: list[dict[str, object]]) -> None:
    best_from_source: dict[tuple[str, int], float] = {}
    best_from_target: dict[tuple[str, int], float] = {}

    for row in rows:
        src = (str(row["stage_a"]), int(row["module_a"]))
        dst = (str(row["stage_b"]), int(row["module_b"]))
        score = float(row["jaccard"])
        best_from_source[src] = max(score, best_from_source.get(src, -1.0))
        best_from_target[dst] = max(score, best_from_target.get(dst, -1.0))

    for row in rows:
        src = (str(row["stage_a"]), int(row["module_a"]))
        dst = (str(row["stage_b"]), int(row["module_b"]))
        score = float(row["jaccard"])
        row["best_from_stage_a"] = math.isclose(score, best_from_source[src], rel_tol=1e-12, abs_tol=1e-12)
        row["best_from_stage_b"] = math.isclose(score, best_from_target[dst], rel_tol=1e-12, abs_tol=1e-12)


def write_tsv(rows: Iterable[dict[str, object]], path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "stage_a",
        "module_a",
        "stage_b",
        "module_b",
        "genes_a",
        "genes_b",
        "shared_genes",
        "union_genes",
        "jaccard",
        "best_from_stage_a",
        "best_from_stage_b",
    ]
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            out_row = dict(row)
            out_row["jaccard"] = f"{float(row['jaccard']):.6f}"
            writer.writerow(out_row)


def plot_similarity(
    rows: list[dict[str, object]],
    sample_order: list[str],
    sample_to_modules: dict[str, dict[int, Path]],
    output_path: Path,
    strip_prefix: str,
    label_threshold: float,
) -> None:
    try:
        import matplotlib.pyplot as plt
        from matplotlib.patches import FancyBboxPatch
    except ImportError as exc:
        raise SystemExit(
            "matplotlib is required for --plot but is not available in this environment."
        ) from exc

    max_modules = max(len(modules) for modules in sample_to_modules.values())
    x_gap = 3.4
    y_gap = 1.5
    box_width = 2.2
    box_height = 0.7

    stage_positions: dict[tuple[str, int], tuple[float, float]] = {}
    for stage_idx, sample in enumerate(sample_order):
        modules = sorted(sample_to_modules[sample], key=int)
        total_height = (len(modules) - 1) * y_gap
        y_start = total_height / 2
        for module_idx, module in enumerate(modules):
            x = stage_idx * x_gap
            y = y_start - module_idx * y_gap
            stage_positions[(sample, module)] = (x, y)

    fig_width = max(10.0, len(sample_order) * 2.8)
    fig_height = max(5.0, max_modules * 1.6 + 2.0)
    fig, ax = plt.subplots(figsize=(fig_width, fig_height))

    for row in rows:
        src = (str(row["stage_a"]), int(row["module_a"]))
        dst = (str(row["stage_b"]), int(row["module_b"]))
        x1, y1 = stage_positions[src]
        x2, y2 = stage_positions[dst]
        score = float(row["jaccard"])
        is_highlight = bool(row["best_from_stage_a"]) or bool(row["best_from_stage_b"])
        color = "#b3b3b3" if is_highlight else "#d0d0d0"
        alpha = 0.85 if is_highlight else 0.45
        linewidth = (0.4 + 5.0 * score) if is_highlight else (0.25 + 2.0 * score)
        ax.plot(
            [x1 + box_width / 2, x2 - box_width / 2],
            [y1, y2],
            color=color,
            linewidth=linewidth,
            alpha=alpha,
            solid_capstyle="round",
            zorder=1,
        )

        if is_highlight and score >= label_threshold:
            x_mid = (x1 + x2) / 2
            y_mid = (y1 + y2) / 2
            ax.text(
                x_mid,
                y_mid + 0.14,
                f"{score:.2f}",
                ha="center",
                va="bottom",
                fontsize=9,
                bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.85, "pad": 0.15},
                zorder=3,
            )

    for stage_idx, sample in enumerate(sample_order):
        modules = sorted(sample_to_modules[sample], key=int)
        color = DEFAULT_COLORS[stage_idx % len(DEFAULT_COLORS)]
        stage_label = shorten_stage_name(sample, strip_prefix)
        for module in modules:
            x, y = stage_positions[(sample, module)]
            patch = FancyBboxPatch(
                (x - box_width / 2, y - box_height / 2),
                box_width,
                box_height,
                boxstyle="round,pad=0.02,rounding_size=0.12",
                linewidth=0,
                facecolor=color,
                alpha=0.95,
                zorder=2,
            )
            ax.add_patch(patch)
            ax.text(
                x,
                y,
                f"{stage_label}_Module{module}",
                ha="center",
                va="center",
                fontsize=10,
                zorder=3,
            )

    ax.text(
        (len(sample_order) - 1) * x_gap / 2,
        max(y for _, y in stage_positions.values()) + 1.2,
        "Similarity of modules across time points",
        ha="center",
        va="bottom",
        fontsize=15,
        fontweight="bold",
    )

    ax.set_xlim(-1.6, (len(sample_order) - 1) * x_gap + 1.6)
    ax.set_ylim(
        min(y for _, y in stage_positions.values()) - 1.1,
        max(y for _, y in stage_positions.values()) + 1.7,
    )
    ax.axis("off")
    fig.tight_layout()
    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def main() -> int:
    args = parse_args()
    output_dir = Path(args.output_dir).resolve()
    if not output_dir.exists():
        raise SystemExit(f"Output directory does not exist: {output_dir}")

    sample_order_file = Path(args.sample_order_file).resolve() if args.sample_order_file else None
    sample_to_modules = discover_modules(output_dir)
    if not sample_to_modules:
        raise SystemExit(f"No module target files found in: {output_dir}")

    sample_order = infer_sample_order(sample_to_modules, sample_order_file)
    if len(sample_order) < 2:
        raise SystemExit("At least two stages are required to compute neighboring-stage Jaccard scores.")

    rows, _gene_sets = compute_neighbor_scores(
        sample_order=sample_order,
        sample_to_modules=sample_to_modules,
        top_n=args.top_n,
        min_specificity=args.min_specificity,
        max_pvalue=args.max_pvalue,
    )

    output_tsv = (
        Path(args.output_tsv).resolve()
        if args.output_tsv
        else output_dir / "neighbor_module_jaccard.tsv"
    )
    write_tsv(rows, output_tsv)

    if args.plot:
        plot_similarity(
            rows=rows,
            sample_order=sample_order,
            sample_to_modules=sample_to_modules,
            output_path=Path(args.plot).resolve(),
            strip_prefix=args.strip_prefix,
            label_threshold=args.label_threshold,
        )

    print(f"Wrote neighboring-stage Jaccard table to {output_tsv}")
    if args.plot:
        print(f"Wrote module similarity plot to {Path(args.plot).resolve()}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
