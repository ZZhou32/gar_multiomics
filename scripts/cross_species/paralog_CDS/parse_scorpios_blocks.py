#!/usr/bin/env python3
"""Parse SCORPIOS-style synteny table into per-species block CSV files.

The input is expected to have:
- A tab-delimited header with species names (first column usually "Spotted gar").
- Rows containing one or more "GENE REGION" pairs per species cell.
- Block separators on lines starting with "---".
"""
# python3 /mnt/research/FishEvoDevoGeno/gar_multiomics/scripts/cross_species/paralog_CDS/parse_scorpios_blocks.py \
# /mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_Cross-species/paralog_CDS/input/scorpio_test.txt \
# --outdir /mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_Cross-species/paralog_CDS/input
from __future__ import annotations

import argparse
import csv
import re
from pathlib import Path
from typing import Dict, List, Sequence, Tuple


GeneRegion = Tuple[str, str]


def slugify(text: str) -> str:
    return re.sub(r"[^a-z0-9]+", "_", text.strip().lower()).strip("_")


def parse_gene_region_cell(cell: str) -> List[GeneRegion]:
    cell = cell.strip()
    if not cell or cell.upper() == "NONE":
        return []

    tokens = cell.split()
    pairs: List[GeneRegion] = []
    i = 0
    while i + 1 < len(tokens):
        gene = tokens[i]
        region = tokens[i + 1]
        pairs.append((gene, region))
        i += 2
    return pairs


def chromosome_from_region(region: str) -> str:
    return region.split(":", 1)[0]


def parse_blocks(lines: Sequence[str], headers: Sequence[str]) -> List[List[Dict[str, str]]]:
    blocks: List[List[Dict[str, str]]] = []
    current_block: List[Dict[str, str]] = []

    for raw in lines:
        line = raw.strip("\n")
        if not line:
            continue
        if line.startswith("---"):
            if current_block:
                blocks.append(current_block)
                current_block = []
            continue

        parts = line.split("\t")
        if len(parts) < len(headers):
            parts.extend([""] * (len(headers) - len(parts)))
        elif len(parts) > len(headers):
            parts = parts[: len(headers)]

        current_block.append(dict(zip(headers, parts)))

    if current_block:
        blocks.append(current_block)

    return blocks


def process_species(
    blocks: Sequence[Sequence[Dict[str, str]]],
    gar_col: str,
    species_col: str,
    block_width: int,
) -> List[Dict[str, str]]:
    species_slug = slugify(species_col)
    out_rows: List[Dict[str, str]] = []

    for block_idx, block_rows in enumerate(blocks, start=1):
        gar_block_name = f"gar_block_{block_idx:0{block_width}d}"

        chrom_to_species_block: Dict[str, int] = {}
        next_block_id = 1

        for row in block_rows:
            for _, species_region in parse_gene_region_cell(row.get(species_col, "")):
                chrom = chromosome_from_region(species_region)
                if chrom not in chrom_to_species_block:
                    chrom_to_species_block[chrom] = next_block_id
                    next_block_id += 1

        for row in block_rows:
            gar_pairs = parse_gene_region_cell(row.get(gar_col, ""))
            if not gar_pairs:
                continue
            _, gar_region = gar_pairs[0]

            species_pairs = parse_gene_region_cell(row.get(species_col, ""))
            for species_gene, species_region in species_pairs:
                chrom = chromosome_from_region(species_region)
                species_block_idx = chrom_to_species_block[chrom]
                species_block_name = (
                    f"{gar_block_name}_{species_slug}_block_{species_block_idx:0{block_width}d}"
                )

                out_rows.append(
                    {
                        "Spotted gar blocks names": gar_block_name,
                        "Spotted gar blocks region": gar_region,
                        f"{species_col} blocks name": species_block_name,
                        f"{species_col} gene name": species_gene,
                        f"{species_col} gene regions": species_region,
                    }
                )

    return out_rows


def main() -> None:
    parser = argparse.ArgumentParser(
        description=(
            "Generate one CSV per non-gar species from a SCORPIOS-like tab-delimited "
            "block file."
        )
    )
    parser.add_argument("input_txt", type=Path, help="Path to input txt file")
    parser.add_argument(
        "-o",
        "--outdir",
        type=Path,
        default=None,
        help="Output directory (default: same directory as input file)",
    )
    parser.add_argument(
        "--gar-column",
        default="Spotted gar",
        help="Header name for spotted gar column (default: Spotted gar)",
    )
    args = parser.parse_args()

    input_path = args.input_txt
    outdir = args.outdir if args.outdir is not None else input_path.parent
    outdir.mkdir(parents=True, exist_ok=True)

    with input_path.open("r", encoding="utf-8") as f:
        all_lines = f.readlines()

    if not all_lines:
        raise ValueError(f"Input file is empty: {input_path}")

    headers = [h.strip() for h in all_lines[0].rstrip("\n").split("\t")]
    body_lines = all_lines[1:]

    if args.gar_column not in headers:
        raise ValueError(
            f"Could not find gar column '{args.gar_column}' in header: {headers}"
        )

    gar_col = args.gar_column
    species_cols = [h for h in headers if h != gar_col]

    blocks = parse_blocks(body_lines, headers)
    block_width = max(2, len(str(len(blocks))))

    for species_col in species_cols:
        species_rows = process_species(blocks, gar_col, species_col, block_width)
        out_path = outdir / f"{slugify(species_col)}_scorpios_blocks.csv"
        fieldnames = [
            "Spotted gar blocks names",
            "Spotted gar blocks region",
            f"{species_col} blocks name",
            f"{species_col} gene name",
            f"{species_col} gene regions",
        ]

        with out_path.open("w", newline="", encoding="utf-8") as f:
            writer = csv.DictWriter(f, fieldnames=fieldnames)
            writer.writeheader()
            writer.writerows(species_rows)

        print(f"Wrote {len(species_rows)} rows to {out_path}")


if __name__ == "__main__":
    main()
