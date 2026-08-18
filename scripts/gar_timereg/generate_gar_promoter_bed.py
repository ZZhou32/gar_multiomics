#!/usr/bin/env python3
"""Generate a GAR promoter BED file from HOMER annotation TSV output."""
import argparse
from pathlib import Path

# python3 /mnt/research/FishEvoDevoGeno/gar_multiomics/scripts/gar_timereg/generate_gar_promoter_bed.py \
#   /mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_ATAC_analysis/homer_annotations/output/noncoding_OCR/Corces_noncoding_OCR.annotated.bed5.tsv \
#   /mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_TimeReg/PECA-master/Data/input/gar_promoter_Corces.bed
def parse_args():
    parser = argparse.ArgumentParser(
        description="Create a promoter BED file from HOMER annotated bed5 TSV." 
                    "Selects rows whose annotation contains 'promoter'."
    )
    parser.add_argument(
        "input_tsv",
        help="HOMER annotated TSV file, e.g. noncoding.annotated.bed5.tsv",
    )
    parser.add_argument(
        "output_bed",
        help="Output BED file path, e.g. gar_promoter.bed",
    )
    parser.add_argument(
        "--keep-score",
        action="store_true",
        help="Include score and strand columns in the output BED file.",
    )
    return parser.parse_args()


def is_promoter_annotation(annotation: str) -> bool:
    if not annotation:
        return False
    return "promoter" in annotation.lower()


def normalize_chr(chrom: str) -> str:
    return chrom.strip()


def parse_line(line: str):
    cols = line.rstrip("\n").split("\t")
    if len(cols) < 4:
        return None
    region_id = cols[0]
    chrom = normalize_chr(cols[1])
    try:
        start = int(cols[2])
        end = int(cols[3])
    except ValueError:
        return None
    # If the file uses 1-based start positions, convert to 0-based BED start.
    # HOMER annotated output frequently stores 1-based start coordinates.
    bed_start = max(0, start - 1)
    bed_end = end
    strand = cols[4] if len(cols) > 4 else "."
    score = cols[5] if len(cols) > 5 else "0"
    annotation = cols[7] if len(cols) > 7 else ""
    annotation2 = cols[8] if len(cols) > 8 else ""
    gene_name = cols[11] if len(cols) > 11 and cols[11].strip() and cols[11].strip().upper() != "NA" else region_id
    return {
        "chrom": chrom,
        "start": bed_start,
        "end": bed_end,
        "name": gene_name,
        "score": score,
        "strand": strand,
        "annotation": annotation,
        "annotation2": annotation2,
    }


def main():
    args = parse_args()
    input_path = Path(args.input_tsv)
    output_path = Path(args.output_bed)

    if not input_path.exists():
        raise SystemExit(f"Input file not found: {input_path}")

    promoter_rows = []
    with input_path.open("r", encoding="utf-8") as infile:
        for line_no, line in enumerate(infile, start=1):
            if not line.strip():
                continue
            row = parse_line(line)
            if row is None:
                continue
            if is_promoter_annotation(row["annotation"]) or is_promoter_annotation(row["annotation2"]):
                promoter_rows.append(row)

    if not promoter_rows:
        raise SystemExit("No promoter annotations found in input file.")

    promoter_rows.sort(key=lambda r: (r["chrom"], r["start"], r["end"]))

    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", encoding="utf-8") as outfile:
        for row in promoter_rows:
            if args.keep_score:
                outfile.write(
                    f"{row['chrom']}\t{row['start']}\t{row['end']}\t{row['name']}\t{row['score']}\t{row['strand']}\n"
                )
            else:
                outfile.write(f"{row['chrom']}\t{row['start']}\t{row['end']}\t{row['name']}\n")

    print(f"Wrote {len(promoter_rows)} promoter regions to {output_path}")


if __name__ == "__main__":
    main()
