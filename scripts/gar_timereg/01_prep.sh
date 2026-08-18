

#!/usr/bin/env bash

# Usage:
#   ./generate_PECA_input_from_TPM.sh /path/to/gar_stage_gene_TPM.csv
# Example:
#   ./generate_PECA_input_from_TPM.sh ../data/gar_stage_gene_TPM.csv
# This creates PECA input files named gar_whole_embryo_21-22.txt, gar_whole_embryo_22-23.txt, etc.
# The output directory is fixed to GAR_TimeReg/input for PECA.
# bash /mnt/research/FishEvoDevoGeno/gar_multiomics/scripts/gar_timereg/01_prep.sh /mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_RNA_analysis/data/gar_stage_gene_TPM.csv

set -euo pipefail

if [[ $# -ne 1 ]]; then
  echo "Usage: $0 <tpm_csv>"
  echo "Converts a CSV with gene_id and stage TPM columns into PECA .txt input files."
  echo "Output files are written to /mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_TimeReg/input."
  exit 1
fi

input_csv="$1"
output_dir="/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_TimeReg/input"

if [[ ! -f "$input_csv" ]]; then
  echo "Error: input file '$input_csv' does not exist." >&2
  exit 1
fi

mkdir -p "$output_dir"

filter_list="$output_dir/filtered_genes.txt"
filtered_tpm_csv="$output_dir/filtered_TPM.csv"
awk -F',' '
NR==1 {next}
{
  max=$2; min=$2
  for (j=3; j<=NF; j++) {
    val=$j + 0
    if (val > max) max=val
    if (val < min) min=val
  }
  if (max > 5 && (min == 0 || max/min >= 2)) {
    print $1
  }
}
' "$input_csv" > "$filter_list"

if [[ ! -s "$filter_list" ]]; then
  echo "Error: no genes passed the filtering criteria." >&2
  exit 1
fi

awk -F',' 'FNR==NR {pass[$1]=1; next} NR==1 || pass[$1] {print}' "$filter_list" "$input_csv" > "$filtered_tpm_csv"

filtered_count=$(wc -l < "$filter_list")
echo "Keeping $filtered_count genes that pass max>5 TPM and at least 2-fold max/min change."
echo "Saved filtered TPM matrix to $filtered_tpm_csv."

header_line=$(head -n 1 "$input_csv")
IFS=',' read -ra cols <<< "$header_line"
num_cols=${#cols[@]}

if [[ $num_cols -le 1 ]]; then
  echo "Error: input CSV appears to have only one column." >&2
  exit 1
fi

for ((i=1; i<num_cols; i++)); do
  sample_header=${cols[i]}

  if [[ "$sample_header" =~ ^st_([0-9]+)_([0-9]+)$ ]]; then
    sample_name="gar_whole_embryo_${BASH_REMATCH[1]}-${BASH_REMATCH[2]}"
  else
    sample_name="$sample_header"
  fi

  output_file="$output_dir/${sample_name}.txt"
  echo "Writing $output_file"
  awk -F',' -v col=$((i+1)) 'FNR==NR {pass[$1]=1; next} NR>1 && pass[$1] {print $1"\t"$col}' "$filter_list" "$input_csv" > "$output_file"
done

echo "Finished generating $((num_cols-1)) PECA input files in $output_dir."
