#!/bin/bash
set -euo pipefail

# generate_genome_100k_windows.sh
#
# Create non-overlapping 100 kb genome windows from a chromosome sizes file.
#
# Usage:
#   bash generate_genome_100k_windows.sh chrom.sizes output.100k.bed
#
# Example:
#   bash generate_genome_100k_windows.sh \
#     /mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_genome_files/GCF_040954835.1.chrom.sizes \
#     /mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_TimeReg/PECA-master/Data/input/genome_100k_gar.bed

/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_TimeReg/PECA-master/Data/input
if [[ $# -ne 2 ]]; then
    echo "Usage: $0 chrom.sizes output.100k.bed" >&2
    exit 1
fi

CHROMSIZES="$1"
OUTBED="$2"
WINDOW_SIZE=100000

if [[ ! -s "$CHROMSIZES" ]]; then
    echo "ERROR: chromosome sizes file not found or empty: $CHROMSIZES" >&2
    exit 1
fi

mkdir -p "$(dirname "$OUTBED")"

awk -v W="$WINDOW_SIZE" 'BEGIN{OFS="\t"}
{
    chrom=$1
    len=$2

    if (chrom == "" || len == "" || len <= 0) {
        next
    }

    for (start=0; start<len; start+=W) {
        end=start+W
        if (end > len) {
            end=len
        }
        print chrom, start, end
    }
}' "$CHROMSIZES" > "$OUTBED"

echo "[DONE] Wrote 100 kb windows:"
echo "  $OUTBED"
echo
echo "[INFO] Window count:"
wc -l "$OUTBED"
