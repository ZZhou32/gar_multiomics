#!/usr/bin/env python3
"""Render a circular Hobrac ALG plot for selected chromosomes and links."""

from __future__ import annotations

import argparse
import math
from collections import defaultdict
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.path import Path as MplPath
from matplotlib.patches import PathPatch


SPECIES = [
    ("zebrafish.GRCz12tu", "zebrafish", "zebrafish.GRCz12tu.bed"),
    ("Lepisosteus_oculatus", "spotted gar", "Lepisosteus_oculatus.bed"),
    ("human.GRCh38.p14", "human", "human.GRCh38.p14.bed"),
]

COLOR_OVERRIDES = {
    "#0b24fb": "#f6b35b",
}

ALG_COLORS = {
    "H": "#47b8eb",
    "I": "#0b24fb",
}


def parse_bed(path: Path):
    coords = {}
    chrom_max = defaultdict(int)
    with path.open() as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            chrom, start, end, gene_id, *_ = line.rstrip("\n").split("\t")
            start_i = int(start)
            end_i = int(end)
            coords[gene_id] = (chrom, start_i, end_i)
            chrom_max[chrom] = max(chrom_max[chrom], start_i, end_i)
    return coords, dict(chrom_max)


def parse_links(path: Path):
    links = []
    with path.open() as handle:
        for line in handle:
            if not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            color_and_name = fields[0]
            color = color_and_name.split("*", 1)[0]
            links.append((color, fields[1], fields[2]))
    return links


def gene_species(gene_id: str) -> str | None:
    for species_key, _, _ in SPECIES:
        if gene_id.startswith(f"{species_key}_"):
            return species_key
    return None


def load_seqid_order(plot_dir: Path):
    order_path = plot_dir / "seqids.gar_middle"
    if not order_path.exists():
        order_path = plot_dir / "seqids"
    lines = [x.strip().split(",") for x in order_path.read_text().splitlines() if x.strip()]
    if order_path.name == "seqids.gar_middle":
        return {
            "zebrafish.GRCz12tu": lines[0],
            "Lepisosteus_oculatus": lines[1],
            "human.GRCh38.p14": lines[2],
        }
    return {
        "Lepisosteus_oculatus": lines[0],
        "zebrafish.GRCz12tu": lines[1],
        "human.GRCh38.p14": lines[2],
    }


def chrom_sort_key(chrom: str):
    label = chrom.removeprefix("chr")
    if label.isdigit():
        return (0, int(label))
    return (1, label)


def arc_points(a0, a1, r=1.0, n=80):
    return [(r * math.cos(a), r * math.sin(a)) for a in [a0 + (a1 - a0) * i / (n - 1) for i in range(n)]]


def draw_arc(ax, a0, a1, radius, color, lw, zorder=3):
    pts = arc_points(a0, a1, radius, max(12, int(abs(a1 - a0) * 80)))
    xs, ys = zip(*pts)
    ax.plot(xs, ys, color=color, lw=lw, solid_capstyle="round", zorder=zorder)


def endpoint(segment, pos):
    a0, a1, length = segment
    frac = 0.5 if length <= 0 else min(1.0, max(0.0, pos / length))
    angle = a0 + frac * (a1 - a0)
    return angle, (math.cos(angle), math.sin(angle))


def draw_link(ax, p0, p1, color, alpha=0.72):
    c0 = (p0[0] * 0.24, p0[1] * 0.24)
    c1 = (p1[0] * 0.24, p1[1] * 0.24)
    path = MplPath([p0, c0, c1, p1], [MplPath.MOVETO, MplPath.CURVE4, MplPath.CURVE4, MplPath.CURVE4])
    patch = PathPatch(path, facecolor="none", edgecolor=color, lw=1.05, alpha=alpha, zorder=1)
    ax.add_patch(patch)


def plot_color(color: str) -> str:
    return COLOR_OVERRIDES.get(color.lower(), color)


def color_to_alg(color: str) -> str | None:
    color = color.lower()
    for alg, alg_color in ALG_COLORS.items():
        if color == alg_color.lower():
            return alg
    return None


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--run-dir",
        default="/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_Cross-species/hobrac/runs/gar_vs_zebrafish_human",
    )
    parser.add_argument("--output", default=None)
    parser.add_argument("--algs", default="H,I", help="Comma-separated ALG IDs to plot, e.g. H, I, or H,I.")
    parser.add_argument("--title", default="ALG H/I synteny links")
    args = parser.parse_args()

    plot_dir = Path(args.run_dir) / "synteny_plots"
    selected_algs = [alg.strip() for alg in args.algs.split(",") if alg.strip()]
    selected_alg_set = set(selected_algs)
    suffix = "".join(selected_algs) if selected_algs else "none"
    output = Path(args.output) if args.output else plot_dir / f"circos_gar_middle_{suffix}_only.png"

    bed_coords = {}
    chrom_lengths = {}
    for key, _, bed_name in SPECIES:
        coords, lengths = parse_bed(plot_dir / bed_name)
        bed_coords[key] = coords
        chrom_lengths[key] = lengths

    link_files = [
        plot_dir / "links.zebrafish.GRCz12tu.Lepisosteus_oculatus.HI_only.simple",
        plot_dir / "links.Lepisosteus_oculatus.human.GRCh38.p14.HI_only.simple",
    ]
    links = []
    selected = defaultdict(set)
    for path in link_files:
        for color, left, right in parse_links(path):
            alg = color_to_alg(color)
            if alg not in selected_alg_set:
                continue
            left_species = gene_species(left)
            right_species = gene_species(right)
            if left_species not in bed_coords or right_species not in bed_coords:
                continue
            if left not in bed_coords[left_species] or right not in bed_coords[right_species]:
                continue
            left_chrom = bed_coords[left_species][left][0]
            right_chrom = bed_coords[right_species][right][0]
            selected[left_species].add(left_chrom)
            selected[right_species].add(right_chrom)
            links.append((alg, color, left_species, left, right_species, right))

    seq_order = load_seqid_order(plot_dir)
    group_ranges_deg = {
        "zebrafish.GRCz12tu": (105, 215),
        "Lepisosteus_oculatus": (225, 335),
        "human.GRCh38.p14": (345, 455),
    }
    gap = math.radians(1.2)
    segments = {}

    fig, ax = plt.subplots(figsize=(12, 12))
    ax.set_aspect("equal")
    ax.axis("off")

    for species_key, display_name, _ in SPECIES:
        chroms = [c for c in seq_order.get(species_key, []) if c in selected[species_key]]
        if not chroms:
            chroms = sorted(selected[species_key], key=chrom_sort_key)
        total_len = sum(chrom_lengths[species_key][c] for c in chroms)
        start_deg, end_deg = group_ranges_deg[species_key]
        span = math.radians(end_deg - start_deg) - gap * max(0, len(chroms) - 1)
        cursor = math.radians(start_deg)

        for chrom in chroms:
            length = chrom_lengths[species_key][chrom]
            chrom_span = span * length / total_len if total_len else span / max(1, len(chroms))
            a0, a1 = cursor, cursor + chrom_span
            segments[(species_key, chrom)] = (a0, a1, length)
            draw_arc(ax, a0, a1, 1.0, "#111111", 8, zorder=4)
            draw_arc(ax, a0, a1, 1.0, "#d9d9d9", 4, zorder=5)

            mid = (a0 + a1) / 2
            lx, ly = 1.10 * math.cos(mid), 1.10 * math.sin(mid)
            label = chrom.removeprefix("chr")
            ax.text(lx, ly, label, ha="center", va="center", fontsize=8, fontweight="bold")
            cursor = a1 + gap

        group_mid = math.radians((start_deg + end_deg) / 2)
        ax.text(
            1.34 * math.cos(group_mid),
            1.34 * math.sin(group_mid),
            display_name,
            ha="center",
            va="center",
            fontsize=13,
            fontweight="bold",
        )

    for alg, color, left_species, left, right_species, right in links:
        left_chrom, left_start, left_end = bed_coords[left_species][left]
        right_chrom, right_start, right_end = bed_coords[right_species][right]
        left_seg = segments.get((left_species, left_chrom))
        right_seg = segments.get((right_species, right_chrom))
        if not left_seg or not right_seg:
            continue
        _, p0 = endpoint(left_seg, (left_start + left_end) / 2)
        _, p1 = endpoint(right_seg, (right_start + right_end) / 2)
        draw_link(ax, p0, p1, plot_color(color))

    legend_handles = [
        Line2D([0], [0], color=plot_color(ALG_COLORS[alg]), lw=4, label=alg)
        for alg in selected_algs
        if alg in ALG_COLORS
    ]
    ax.legend(handles=legend_handles, title="ALGs", loc="upper right", frameon=False, fontsize=12, title_fontsize=13)
    if args.title:
        fig.suptitle(args.title, fontsize=16, fontweight="bold", y=0.96)
    ax.set_xlim(-1.45, 1.45)
    ax.set_ylim(-1.45, 1.45)
    fig.savefig(output, dpi=220, bbox_inches="tight")
    print(f"Wrote {output}")
    print(
        f"Plotted {len(links)} {','.join(selected_algs)} links across "
        f"{sum(len(v) for v in selected.values())} species-chromosome sectors."
    )


if __name__ == "__main__":
    main()
