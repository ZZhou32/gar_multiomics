#!/usr/bin/env python3
"""Generate a VTK file for visualizing TADs by size.

This script expects a FLAMINGO-style coordinate file with columns:
  chrom, start, end, x, y, z
and a TAD BED file with columns:
  chrom, start, end

Output is a legacy VTK PolyData file where each point is colored by its TAD size.
"""

import argparse
import csv
import gzip
from collections import defaultdict


def open_text(path):
    if path.endswith(".gz"):
        return gzip.open(path, mode="rt", newline=""
        )
    return open(path, newline="")


def read_table(path, delimiter="\t", min_columns=1):
    rows = []
    with open_text(path) as handle:
        reader = csv.reader(handle, delimiter=delimiter)
        for raw in reader:
            if not raw:
                continue
            row = [cell.strip() for cell in raw]
            if row[0].startswith("#"):
                continue
            if len(row) < min_columns:
                continue
            rows.append(row)
    return rows


def read_flamingo_coordinates(path):
    rows = read_table(path, min_columns=6)
    points = []
    for row in rows:
        chrom, start, end, x, y, z = row[:6]
        try:
            points.append({
                "chrom": chrom,
                "start": int(start),
                "end": int(end),
                "x": float(x),
                "y": float(y),
                "z": float(z),
                "tad_size": 0.0,
                "tad_index": -1,
            })
        except ValueError:
            raise ValueError(
                f"Invalid coordinate row in {path}: {row[:6]}\n"
                "Expected chrom,start,end,x,y,z with numeric coordinates."
            )
    return points


def parse_tad_rows(rows, path):
    tads_by_chrom = defaultdict(list)
    for idx, row in enumerate(rows):
        if len(row) >= 6:
            chrom = row[0]
            start = row[1]
            end = row[5]
        else:
            chrom, start, end = row[:3]

        try:
            start = int(start)
            end = int(end)
        except ValueError:
            raise ValueError(
                f"Invalid TAD row in {path}: {row[:3]}\n"
                "Expected chrom,start,end with numeric coordinates."
            )
        if end <= start:
            raise ValueError(f"TAD end must be > start: {row[:3]}")
        tads_by_chrom[chrom].append({
            "start": start,
            "end": end,
            "size": float(end - start),
            "index": idx,
        })
    for chrom in tads_by_chrom:
        tads_by_chrom[chrom].sort(key=lambda tad: tad["start"])
    return tads_by_chrom


def read_tad_bed(path):
    rows = read_table(path, min_columns=3)
    return parse_tad_rows(rows, path)


def read_tad_bedpe(path):
    rows = read_table(path, min_columns=6)
    return parse_tad_rows(rows, path)


def assign_tads(points, tads_by_chrom):
    for point in points:
        chrom = point["chrom"]
        if chrom not in tads_by_chrom:
            continue
        for tad in tads_by_chrom[chrom]:
            if tad["start"] < point["end"] and tad["end"] > point["start"]:
                point["tad_size"] = tad["size"]
                point["tad_index"] = tad["index"]
                break
    return points


def build_vtk(points, output_path, scalar_name="tad_size"):
    with open(output_path, "w", newline="") as output:
        output.write("# vtk DataFile Version 3.0\n")
        output.write("TAD size visualization\n")
        output.write("ASCII\n")
        output.write("DATASET POLYDATA\n")
        output.write(f"POINTS {len(points)} float\n")

        for pt in points:
            output.write(f"{pt['x']} {pt['y']} {pt['z']}\n")

        output.write(f"\nVERTICES {len(points)} {len(points) * 2}\n")
        for idx in range(len(points)):
            output.write(f"1 {idx}\n")

        output.write(f"\nPOINT_DATA {len(points)}\n")
        output.write(f"SCALARS {scalar_name} float 1\n")
        output.write("LOOKUP_TABLE default\n")
        for pt in points:
            output.write(f"{pt[scalar_name]}\n")


def build_points_from_tads(tads_by_chrom):
    chrom_index = {chrom: idx for idx, chrom in enumerate(sorted(tads_by_chrom))}
    points = []
    for chrom, tads in tads_by_chrom.items():
        chrom_id = chrom_index[chrom]
        for tad in tads:
            center = (tad["start"] + tad["end"]) / 2.0
            points.append({
                "chrom": chrom,
                "start": tad["start"],
                "end": tad["end"],
                "x": float(chrom_id),
                "y": center,
                "z": 0.0,
                "tad_size": tad["size"],
                "tad_index": tad["index"],
            })
    return points


def write_tad_vtk(tad_file, output_file, coordinates_file=None):
    if coordinates_file is not None:
        points = read_flamingo_coordinates(coordinates_file)
        tads_by_chrom = read_tad_bedpe(tad_file) if tad_file.endswith(".bedpe") or tad_file.endswith(".bedpe.gz") else read_tad_bed(tad_file)
        assign_tads(points, tads_by_chrom)
    else:
        tads_by_chrom = read_tad_bedpe(tad_file) if tad_file.endswith(".bedpe") or tad_file.endswith(".bedpe.gz") else read_tad_bed(tad_file)
        points = build_points_from_tads(tads_by_chrom)

    build_vtk(points, output_file, scalar_name="tad_size")


def parse_args():
    parser = argparse.ArgumentParser(
        description="Generate a VTK file from TAD intervals or TAD bedpe.gz output."
    )
    parser.add_argument(
        "--tads",
        required=True,
        help="BED or BEDPE file with TAD intervals. gzip-compressed files are supported.",
    )
    parser.add_argument(
        "--coordinates",
        required=False,
        help="Optional FLAMINGO coordinate file with columns: chrom start end x y z.",
    )
    parser.add_argument(
        "--output",
        required=True,
        help="Output VTK filename.",
    )
    return parser.parse_args()


if __name__ == "__main__":
    args = parse_args()
    write_tad_vtk(args.tads, args.output, args.coordinates)
