#!/usr/bin/env python3
"""Create compact UpSet-style plots from a GAR ATAC presence/absence matrix.

This script accepts matrix columns named either as clean stages, for example:
    21-22, 22-23, ...

or as stage-prefixed peak filenames, for example:
    21-22_pooled_anyRepOverlap.narrowPeak

The plotted/processed stage names are normalized internally to clean stage labels.
"""

from __future__ import annotations

import argparse
import os
import re
import tempfile
from pathlib import Path
from typing import Iterable

# Keep matplotlib writable on shared systems without a home config dir.
os.environ.setdefault("MPLCONFIGDIR", tempfile.mkdtemp(prefix="matplotlib-"))

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import pandas as pd
from matplotlib import gridspec
from matplotlib import ticker


REPO_ROOT = Path(__file__).resolve().parents[4]

STAGE_ORDER = [
    "21-22",
    "22-23",
    "24-25",
    "25-26",
    "27-28",
    "28-29",
    "30-31",
    "31-32",
    "32-33",
    "33-34",
]

GROUPS = {
    "A": ["21-22", "22-23", "24-25", "25-26", "27-28", "28-29"],  # Early
    "B": ["30-31", "31-32", "32-33", "33-34"],  # Late
}

GROUP_LABELS = {
    "A": "Early",
    "B": "Late",
}

METADATA_COLS = {"chr", "chrom", "start", "end", "peak_id", "name"}

EARLY_COLOR = "#9ecae1"
LATE_COLOR = "#fdd0a2"
ALL_STAGES_COLOR = "#d7301f"
DEFAULT_BAR_COLOR = "#4C72B0"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Create compact UpSet-style plots from a presence/absence matrix TSV."
    )
    parser.add_argument(
        "-i",
        "--input",
        default=str(
            REPO_ROOT
            / "GAR_ATAC_analysis/stage_analysis/output"
            / "Gar_ATAC_whole_embryo_NONCODING_presence_absence_matrix.tsv"
        ),
        help=(
            "Input TSV with metadata columns and 0/1 stage columns. Stage columns may be "
            "clean names like '21-22' or prefixed filenames like "
            "'21-22_pooled_anyRepOverlap.narrowPeak'."
        ),
    )
    parser.add_argument(
        "-o",
        "--output",
        default=str(
            REPO_ROOT
            / "GAR_ATAC_analysis/stage_analysis/output"
            / "Gar_ATAC_whole_embryo_NONCODING_upset_plot.png"
        ),
        help="Output path for the grouped-stage plot.",
    )
    parser.add_argument(
        "--adjacent-output",
        default=str(
            REPO_ROOT
            / "GAR_ATAC_analysis/stage_analysis/output"
            / "Gar_ATAC_whole_embryo_NONCODING_adjacent_stage_upset_plot.png"
        ),
        help=(
            "Output path for the neighboring-stage plot with grouped categories appended "
            "on the right."
        ),
    )
    parser.add_argument(
        "--a-not-b-strict-output",
        default=str(
            REPO_ROOT
            / "GAR_ATAC_analysis/stage_analysis/output"
            / "Gar_ATAC_whole_embryo_NONCODING_A_all_not_B_upset_plot.png"
        ),
        help="Output path for peaks present in all A/Early stages and absent from all B/Late stages.",
    )
    parser.add_argument(
        "--a-not-b-allow-one-missing-output",
        default=str(
            REPO_ROOT
            / "GAR_ATAC_analysis/stage_analysis/output"
            / "Gar_ATAC_whole_embryo_NONCODING_A_allow1missing_not_B_upset_plot.png"
        ),
        help=(
            "Output path for peaks present in A/Early stages allowing one missing "
            "A stage, and absent from all B/Late stages."
        ),
    )
    parser.add_argument(
        "--grouped-peaks-output-dir",
        default=str(
            REPO_ROOT
            / "GAR_ATAC_analysis/stage_analysis/output"
            / "grouped_category_peak_lists"
        ),
        help="Directory to write one peak TSV per grouped-stage category.",
    )
    parser.add_argument(
        "--min-size",
        type=int,
        default=1,
        help="Minimum intersection size to keep.",
    )
    parser.add_argument(
        "--strict-exclusive",
        action="store_true",
        help=(
            "For adjacent-stage plots, require peaks to be present in selected stages "
            "and absent from all other stages. Grouped A/B categories are already exclusive."
        ),
    )
    return parser.parse_args()


def resolve_repo_path(path_str: str) -> Path:
    """Resolve absolute paths, cwd-relative paths, or repo-relative paths."""
    path = Path(path_str).expanduser()
    if path.is_absolute():
        return path

    cwd_candidate = Path.cwd() / path
    if cwd_candidate.exists():
        return cwd_candidate

    repo_candidate = REPO_ROOT / path
    if repo_candidate.exists():
        return repo_candidate

    parts = path.parts
    if parts and parts[0] == REPO_ROOT.name:
        trimmed_candidate = REPO_ROOT.joinpath(*parts[1:])
        if trimmed_candidate.exists():
            return trimmed_candidate

    return repo_candidate


def clean_stage_name(column_name: str) -> str | None:
    """Return clean stage name from a matrix column, or None if not a stage column."""
    # Examples matched:
    #   21-22
    #   21-22_pooled_anyRepOverlap.narrowPeak
    #   21-22.anySuffix
    # The suffix must start with a non-digit, avoiding accidental matches to longer IDs.
    match = re.match(r"^(\d{2}-\d{2})(?:$|[^0-9])", str(column_name))
    if not match:
        return None
    return match.group(1)


def load_matrix(path: Path) -> tuple[pd.DataFrame, pd.DataFrame, list[str]]:
    """Read matrix and normalize stage-like columns to clean stage names."""
    if not path.exists():
        raise FileNotFoundError(f"Input matrix does not exist: {path}")

    df = pd.read_csv(path, sep="\t", low_memory=False)

    stage_col_map: dict[str, str] = {}
    reverse_map: dict[str, str] = {}

    for col in df.columns:
        if str(col) in METADATA_COLS:
            continue

        stage = clean_stage_name(str(col))
        if stage is None:
            continue

        if stage in reverse_map:
            raise ValueError(
                f"Multiple columns map to clean stage '{stage}': "
                f"'{reverse_map[stage]}' and '{col}'"
            )

        stage_col_map[str(col)] = stage
        reverse_map[stage] = str(col)

    if not stage_col_map:
        raise ValueError(
            "No stage columns were found. Expected columns like '21-22' or "
            "'21-22_pooled_anyRepOverlap.narrowPeak'."
        )

    original_stage_cols = list(stage_col_map.keys())
    matrix = df[original_stage_cols].apply(pd.to_numeric, errors="coerce").fillna(0)
    matrix = (matrix > 0).astype(int).rename(columns=stage_col_map)

    # Keep biological stage order first; append any extra stage-like columns afterward.
    stage_cols = [stage for stage in STAGE_ORDER if stage in matrix.columns]
    stage_cols.extend(stage for stage in matrix.columns if stage not in stage_cols)
    matrix = matrix.loc[:, stage_cols]

    # Add clean 0/1 stage columns to the output dataframe so peak lists use clean headers.
    output_df = df.copy()
    for stage in stage_cols:
        output_df[stage] = matrix[stage].values

    return output_df, matrix, stage_cols


def validate_groups(stage_cols: list[str]) -> dict[str, list[str]]:
    missing = [
        stage
        for stages in GROUPS.values()
        for stage in stages
        if stage not in stage_cols
    ]
    if missing:
        missing_str = ", ".join(missing)
        present_str = ", ".join(stage_cols)
        raise ValueError(
            f"Missing grouped stage columns in input matrix: {missing_str}\n"
            f"Detected clean stage columns: {present_str}"
        )
    return GROUPS


def format_group_label(active_groups: Iterable[str]) -> str:
    active = set(active_groups)
    if active == {"A"}:
        return "All Early\nNo Late"
    if active == {"B"}:
        return "All Late\nNo Early"
    if active == {"A", "B"}:
        return "All Stages"
    return " + ".join(GROUP_LABELS.get(group, group) for group in sorted(active))


def build_grouped_category_specs(
    matrix: pd.DataFrame,
    stage_cols: list[str],
    groups: dict[str, list[str]],
    strict_exclusive: bool = False,
) -> list[tuple[str, pd.Series, pd.Series]]:
    """Build major grouped A/B categories."""
    group_presence = pd.DataFrame(index=matrix.index)
    group_absence = pd.DataFrame(index=matrix.index)

    for group_name, group_stages in groups.items():
        group_presence[group_name] = matrix[group_stages].eq(1).all(axis=1)
        group_absence[group_name] = matrix[group_stages].eq(0).all(axis=1)

    all_groups_mask = group_presence.all(axis=1)
    base_categories = [
        (format_group_label({"A"}), group_presence["A"] & group_absence["B"], {"A"}),
        (format_group_label({"B"}), group_absence["A"] & group_presence["B"], {"B"}),
        (format_group_label({"A", "B"}), all_groups_mask, {"A", "B"}),
    ]

    category_specs: list[tuple[str, pd.Series, pd.Series]] = []
    for label, mask, active_groups in base_categories:
        stage_pattern = pd.Series(0, index=stage_cols, dtype=int)
        for group_name in active_groups:
            stage_pattern.loc[groups[group_name]] = 1

        if strict_exclusive:
            active_stages = list(stage_pattern[stage_pattern == 1].index)
            inactive_stages = list(stage_pattern[stage_pattern == 0].index)
            active_mask = matrix[active_stages].eq(1).all(axis=1)
            inactive_mask = (
                matrix[inactive_stages].eq(0).all(axis=1)
                if inactive_stages
                else pd.Series(True, index=matrix.index)
            )
            mask = active_mask & inactive_mask

        category_specs.append((label, mask, stage_pattern))

    return category_specs


def build_ordered_group_intersections(
    matrix: pd.DataFrame,
    stage_cols: list[str],
    groups: dict[str, list[str]],
    strict_exclusive: bool = False,
) -> pd.DataFrame:
    rows = []
    for label, mask, stage_pattern in build_grouped_category_specs(
        matrix, stage_cols, groups, strict_exclusive=strict_exclusive
    ):
        row = {"label": label, "count": int(mask.sum())}
        row.update(stage_pattern.to_dict())
        rows.append(row)

    return pd.DataFrame(rows)


def build_adjacent_stage_intersections(
    matrix: pd.DataFrame,
    stage_cols: list[str],
    strict_exclusive: bool = False,
) -> pd.DataFrame:
    rows = []

    for left_stage, right_stage in zip(stage_cols[:-1], stage_cols[1:]):
        mask = (matrix[left_stage] == 1) & (matrix[right_stage] == 1)

        if strict_exclusive:
            other_stages = [
                stage for stage in stage_cols if stage not in {left_stage, right_stage}
            ]
            if other_stages:
                mask = mask & matrix[other_stages].eq(0).all(axis=1)

        stage_pattern = pd.Series(0, index=stage_cols, dtype=int)
        stage_pattern[left_stage] = 1
        stage_pattern[right_stage] = 1

        row = {
            "label": f"{left_stage}\n+\n{right_stage}",
            "count": int(mask.sum()),
        }
        row.update(stage_pattern.to_dict())
        rows.append(row)

    return pd.DataFrame(rows)


def active_groups_for_pattern(
    row: pd.Series,
    groups: dict[str, list[str]],
) -> set[str]:
    active_groups: set[str] = set()
    for group_name, group_stages in groups.items():
        if any(int(row[stage]) == 1 for stage in group_stages):
            active_groups.add(group_name)
    return active_groups


def choose_intersection_bar_color(
    label: str,
    row: pd.Series,
    groups: dict[str, list[str]],
) -> str:
    if label == "All Stages":
        return ALL_STAGES_COLOR

    active_groups = active_groups_for_pattern(row, groups)
    if active_groups == {"A"}:
        return EARLY_COLOR
    if active_groups == {"B"}:
        return LATE_COLOR
    # Mixed early/late intersections, including the stage-boundary neighbor, share
    # the late-side highlight unless they span all stages (handled above in red).
    return LATE_COLOR


def add_bar_colors(
    intersections: pd.DataFrame,
    groups: dict[str, list[str]],
) -> pd.DataFrame:
    colored = intersections.copy()
    colored["bar_color"] = [
        choose_intersection_bar_color(row["label"], row, groups)
        for _, row in colored.iterrows()
    ]
    return colored


def build_combined_stage_intersections(
    matrix: pd.DataFrame,
    stage_cols: list[str],
    groups: dict[str, list[str]],
    strict_exclusive: bool = False,
) -> pd.DataFrame:
    adjacent = build_adjacent_stage_intersections(
        matrix,
        stage_cols,
        strict_exclusive=strict_exclusive,
    )
    grouped = build_ordered_group_intersections(
        matrix,
        stage_cols,
        groups,
        strict_exclusive=strict_exclusive,
    )
    combined = pd.concat([adjacent, grouped], ignore_index=True)
    return add_bar_colors(combined, groups)


def stage_set_size_colors(
    stage_cols: list[str],
    groups: dict[str, list[str]],
) -> list[str]:
    early_stages = set(groups["A"])
    late_stages = set(groups["B"])
    colors = []
    for stage in stage_cols:
        if stage in early_stages:
            colors.append(EARLY_COLOR)
        elif stage in late_stages:
            colors.append(LATE_COLOR)
        else:
            colors.append(DEFAULT_BAR_COLOR)
    return colors


def label_a_not_b_pattern(
    row: pd.Series,
    stage_cols: list[str],
    groups: dict[str, list[str]],
) -> str:
    a_stages = groups["A"]
    b_stages = groups["B"]
    a_present = [stage for stage in a_stages if int(row[stage]) == 1]
    b_present = [stage for stage in b_stages if int(row[stage]) == 1]

    if len(a_present) == len(a_stages) and not b_present:
        return "All Early\nNo Late"

    if len(a_present) >= len(a_stages) - 1 and not b_present:
        missing_a = [stage for stage in a_stages if int(row[stage]) == 0]
        if missing_a:
            return f"Early except\n{missing_a[0]}\nNo Late"
        return "All Early\nNo Late"

    on_stages = [stage for stage in stage_cols if int(row[stage]) == 1]
    if not on_stages:
        return "None"
    return " + ".join(on_stages)


def build_ab_filtered_intersections(
    matrix: pd.DataFrame,
    stage_cols: list[str],
    groups: dict[str, list[str]],
    allowed_missing_in_a: int = 0,
) -> pd.DataFrame:
    """Build exact patterns among peaks present in most/all A stages and absent in B."""
    a_stages = groups["A"]
    b_stages = groups["B"]

    if allowed_missing_in_a < 0:
        raise ValueError("allowed_missing_in_a must be >= 0.")
    if allowed_missing_in_a >= len(a_stages):
        raise ValueError(
            "allowed_missing_in_a is too large; it must be smaller than number of A stages."
        )

    min_a_present = len(a_stages) - allowed_missing_in_a
    a_presence = matrix[a_stages].sum(axis=1)
    b_absent = matrix[b_stages].eq(0).all(axis=1)
    selected = (a_presence >= min_a_present) & b_absent

    selected_matrix = matrix.loc[selected, stage_cols]
    if selected_matrix.empty:
        return pd.DataFrame(columns=["label", "count", *stage_cols])

    pattern_counts = (
        selected_matrix.groupby(stage_cols, dropna=False)
        .size()
        .reset_index(name="count")
        .sort_values(by="count", ascending=False, kind="stable")
        .reset_index(drop=True)
    )

    labels = [
        label_a_not_b_pattern(row, stage_cols, groups)
        for _, row in pattern_counts.iterrows()
    ]
    pattern_counts.insert(0, "label", labels)

    return pattern_counts


def sanitize_label(label: str) -> str:
    cleaned = re.sub(r"[^A-Za-z0-9]+", "_", label.strip().lower())
    cleaned = re.sub(r"_+", "_", cleaned).strip("_")
    return cleaned or "category"


def write_grouped_category_peak_lists(
    input_df: pd.DataFrame,
    matrix: pd.DataFrame,
    stage_cols: list[str],
    groups: dict[str, list[str]],
    output_dir: Path,
    min_size: int,
    strict_exclusive: bool = False,
) -> list[Path]:
    category_specs = build_grouped_category_specs(
        matrix, stage_cols, groups, strict_exclusive=strict_exclusive
    )
    output_dir.mkdir(parents=True, exist_ok=True)

    preferred_metadata = ["peak_id", "chr", "chrom", "start", "end", "name"]
    metadata_cols = [col for col in preferred_metadata if col in input_df.columns]
    write_cols = metadata_cols + stage_cols

    written_files: list[Path] = []
    for label, mask, _ in category_specs:
        subset = input_df.loc[mask, write_cols].copy()
        if len(subset) < min_size:
            continue

        out_path = output_dir / f"{sanitize_label(label)}.tsv"
        subset.to_csv(out_path, sep="\t", index=False)
        written_files.append(out_path)

    return written_files


def filter_min_size(intersections: pd.DataFrame, min_size: int, label: str) -> pd.DataFrame:
    filtered = intersections.loc[intersections["count"] >= min_size].copy()
    if filtered.empty:
        raise ValueError(f"No {label} intersections remain after min-size filtering.")
    return filtered


def plot_upset(
    intersections: pd.DataFrame,
    stage_cols: list[str],
    set_sizes: pd.Series,
    output_path: Path,
    title: str,
) -> None:
    """Draw a compact UpSet-style plot without depending on upsetplot."""
    n_intersections = len(intersections)
    n_sets = len(stage_cols)

    if n_intersections <= 3:
        width = max(6.5, n_intersections * 1.4 + 4.5)
        height = max(6.0, n_sets * 0.42 + 2.8)
    else:
        width = max(9.0, min(16.0, n_intersections * 0.85 + 4.0))
        height = max(8.0, n_sets * 0.50 + 4.0)

    fig = plt.figure(figsize=(width, height), constrained_layout=True)
    gs = gridspec.GridSpec(
        2,
        2,
        figure=fig,
        width_ratios=[1.5, 4.7],
        height_ratios=[3.1, 2.5],
        wspace=0.04,
        hspace=0.04,
    )

    ax_empty = fig.add_subplot(gs[0, 0])
    ax_bar = fig.add_subplot(gs[0, 1])
    ax_sets = fig.add_subplot(gs[1, 0])
    ax_matrix = fig.add_subplot(gs[1, 1], sharex=ax_bar)

    ax_empty.axis("off")

    x = list(range(n_intersections))
    major_nbins = 5 if n_intersections <= 3 else 7
    matrix_color = "#222222"
    inactive_color = "#D9D9D9"
    row_background = "#F7F7F7"
    bar_colors = (
        intersections["bar_color"].tolist()
        if "bar_color" in intersections.columns
        else [DEFAULT_BAR_COLOR] * n_intersections
    )

    # Top intersection-size bars.
    ax_bar.bar(x, intersections["count"], color=bar_colors, width=0.72)
    ax_bar.set_ylabel("Intersection size")
    ax_bar.spines["top"].set_visible(False)
    ax_bar.spines["right"].set_visible(False)
    ax_bar.tick_params(axis="x", bottom=False, labelbottom=False)
    ax_bar.set_xlim(-0.7, n_intersections - 0.3)
    ax_bar.yaxis.set_major_locator(ticker.MaxNLocator(nbins=major_nbins, integer=True))
    ax_bar.grid(axis="y", color="#ECECEC", linewidth=0.8)
    ax_bar.set_axisbelow(True)

    max_count = max(float(intersections["count"].max()), 1.0)
    ax_bar.set_ylim(0, max_count * 1.15)
    for idx, count in enumerate(intersections["count"]):
        ax_bar.text(
            idx,
            count + max_count * 0.02,
            str(int(count)),
            ha="center",
            va="bottom",
            fontsize=8,
        )

    # Left set-size bars.
    y_positions = list(range(n_sets))
    set_sizes = set_sizes.reindex(stage_cols).fillna(0)
    set_bar_colors = stage_set_size_colors(stage_cols, GROUPS)
    ax_sets.barh(
        y_positions,
        set_sizes.loc[stage_cols],
        color=set_bar_colors,
        height=0.56,
    )
    ax_sets.set_yticks(y_positions)
    ax_sets.set_yticklabels(stage_cols)
    ax_sets.invert_xaxis()
    ax_sets.invert_yaxis()
    ax_sets.set_xlabel("Set size")
    ax_sets.spines["top"].set_visible(False)
    ax_sets.spines["right"].set_visible(False)
    ax_sets.xaxis.set_major_locator(ticker.MaxNLocator(nbins=major_nbins, integer=True))
    ax_sets.xaxis.set_minor_locator(ticker.AutoMinorLocator(2))
    ax_sets.tick_params(axis="x", which="minor", length=2)
    ax_sets.tick_params(axis="x", labelsize=8)
    ax_sets.grid(axis="x", which="major", color="#E6E6E6", linewidth=0.8)
    ax_sets.grid(axis="x", which="minor", color="#F2F2F2", linewidth=0.5)
    ax_sets.set_axisbelow(True)

    # Bottom dot matrix.
    ax_matrix.set_yticks(y_positions)
    ax_matrix.set_yticklabels(stage_cols)
    ax_matrix.invert_yaxis()
    ax_matrix.set_xlabel("Intersection category")
    ax_matrix.spines["top"].set_visible(False)
    ax_matrix.spines["right"].set_visible(False)
    ax_matrix.spines["left"].set_visible(False)
    ax_matrix.set_xticks(x)

    # Short/multiline labels should stay horizontal; fallback to rotation only for many columns.
    rotation = 0 if n_intersections <= 14 else 90
    ax_matrix.set_xticklabels(
        intersections["label"],
        rotation=rotation,
        ha="center" if rotation == 0 else "right",
        fontsize=8,
    )

    for row_idx in range(n_sets):
        if row_idx % 2 == 0:
            ax_matrix.axhspan(
                row_idx - 0.5,
                row_idx + 0.5,
                color=row_background,
                zorder=0,
            )

    for idx, (_, row) in enumerate(intersections.iterrows()):
        present_rows = []
        for stage_idx, stage in enumerate(stage_cols):
            value = int(row[stage])
            color = matrix_color if value == 1 else inactive_color
            size = 46 if value == 1 else 18
            ax_matrix.scatter(idx, stage_idx, color=color, s=size, zorder=3)
            if value == 1:
                present_rows.append(stage_idx)

        if len(present_rows) >= 2:
            ax_matrix.plot(
                [idx, idx],
                [min(present_rows), max(present_rows)],
                color=matrix_color,
                linewidth=1.5,
                zorder=2,
            )

    ax_matrix.set_xlim(-0.7, n_intersections - 0.3)
    ax_matrix.set_ylim(n_sets - 0.5, -0.5)

    fig.suptitle(title, fontsize=11)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    args = parse_args()

    input_path = resolve_repo_path(args.input)
    output_path = resolve_repo_path(args.output)
    adjacent_output_path = resolve_repo_path(args.adjacent_output)
    a_not_b_strict_output_path = resolve_repo_path(args.a_not_b_strict_output)
    a_not_b_allow_one_output_path = resolve_repo_path(
        args.a_not_b_allow_one_missing_output
    )
    grouped_peaks_output_dir = resolve_repo_path(args.grouped_peaks_output_dir)

    input_df, matrix, stage_cols = load_matrix(input_path)

    print(f"[INFO] Input matrix: {input_path}")
    print(f"[INFO] Clean stage columns: {', '.join(stage_cols)}")
    print(f"[INFO] Matrix shape: {matrix.shape[0]} peaks x {matrix.shape[1]} stages")

    groups = validate_groups(stage_cols)
    set_sizes = matrix.sum(axis=0).reindex(stage_cols)

    grouped_intersections = filter_min_size(
        add_bar_colors(
            build_ordered_group_intersections(
                matrix,
                stage_cols,
                groups,
                strict_exclusive=args.strict_exclusive,
            ),
            groups,
        ),
        args.min_size,
        "grouped-stage",
    )

    adjacent_intersections = filter_min_size(
        build_combined_stage_intersections(
            matrix,
            stage_cols,
            groups,
            strict_exclusive=args.strict_exclusive,
        ),
        args.min_size,
        "adjacent-stage/grouped",
    )

    a_not_b_strict_intersections = filter_min_size(
        build_ab_filtered_intersections(
            matrix,
            stage_cols,
            groups,
            allowed_missing_in_a=0,
        ),
        args.min_size,
        "A-all/B-none strict",
    )

    a_not_b_allow_one_intersections = filter_min_size(
        build_ab_filtered_intersections(
            matrix,
            stage_cols,
            groups,
            allowed_missing_in_a=1,
        ),
        args.min_size,
        "A-allow1missing/B-none",
    )

    suffix = " (strict-exclusive)" if args.strict_exclusive else ""

    plot_upset(
        grouped_intersections,
        stage_cols,
        set_sizes,
        output_path,
        f"Gar whole embryo noncoding peaks: grouped-stage plot{suffix}",
    )
    plot_upset(
        adjacent_intersections,
        stage_cols,
        set_sizes,
        adjacent_output_path,
        f"Gar whole embryo noncoding peaks: neighboring stages + grouped categories{suffix}",
    )
    plot_upset(
        a_not_b_strict_intersections,
        stage_cols,
        set_sizes,
        a_not_b_strict_output_path,
        "Gar whole embryo noncoding peaks: all Early stages, no Late stages",
    )
    plot_upset(
        a_not_b_allow_one_intersections,
        stage_cols,
        set_sizes,
        a_not_b_allow_one_output_path,
        "Gar whole embryo noncoding peaks: Early allows one missing, no Late stages",
    )

    grouped_peak_files = write_grouped_category_peak_lists(
        input_df,
        matrix,
        stage_cols,
        groups,
        grouped_peaks_output_dir,
        min_size=args.min_size,
        strict_exclusive=args.strict_exclusive,
    )

    print(f"[DONE] Saved grouped-stage plot: {output_path}")
    print(f"[DONE] Saved adjacent-stage plot: {adjacent_output_path}")
    print(f"[DONE] Saved A-all/B-none plot: {a_not_b_strict_output_path}")
    print(f"[DONE] Saved A-allow1missing/B-none plot: {a_not_b_allow_one_output_path}")
    print(f"[DONE] Saved grouped category peak lists: {grouped_peaks_output_dir}")
    for peak_file in grouped_peak_files:
        print(f"  - {peak_file}")


if __name__ == "__main__":
    main()
