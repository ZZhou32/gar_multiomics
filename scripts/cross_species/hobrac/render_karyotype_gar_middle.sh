#!/bin/bash
set -euo pipefail

PROJECT="/mnt/research/FishEvoDevoGeno/gar_multiomics"
RUN_DIR="${1:-${PROJECT}/GAR_Cross-species/hobrac/runs/gar_vs_zebrafish_human}"
ENVDIR="${PROJECT}/GAR_Cross-species/hobrac/envs/hobrac"
PLOT_DIR="${RUN_DIR}/synteny_plots"

SEQIDS_IN="${PLOT_DIR}/seqids"
GENE_CHAINS="${PLOT_DIR}/gene_chains.tsv"

if [[ ! -d "${PLOT_DIR}" ]]; then
    echo "Missing synteny plot directory: ${PLOT_DIR}" >&2
    exit 1
fi

for file in "${SEQIDS_IN}" "${GENE_CHAINS}" \
    "${PLOT_DIR}/zebrafish.GRCz12tu.bed" \
    "${PLOT_DIR}/Lepisosteus_oculatus.bed" \
    "${PLOT_DIR}/human.GRCh38.p14.bed" \
    "${PLOT_DIR}/links.Lepisosteus_oculatus.zebrafish.GRCz12tu.simple"; do
    if [[ ! -s "${file}" ]]; then
        echo "Missing required file: ${file}" >&2
        exit 1
    fi
done

unset PYTHONPATH
unset PYTHONHOME
export PYTHONNOUSERSITE=1
export MPLCONFIGDIR="${RUN_DIR}/.cache/matplotlib"
mkdir -p "${MPLCONFIGDIR}"

if [[ -s /mnt/home/zhouzeh2/anaconda3/etc/profile.d/conda.sh ]]; then
    source /mnt/home/zhouzeh2/anaconda3/etc/profile.d/conda.sh
fi

conda activate "${ENVDIR}"

cd "${PLOT_DIR}"

awk '{line[NR] = $0} END {print line[2]; print line[1]; print line[3]}' seqids > seqids.gar_middle

awk -F'\t' '
FILENAME == "gene_chains.tsv" && NR > 1 {
    if (($2 == "H" || $2 == "I") && $4 != "lightgrey" && $4 != "") {
        alg[$3] = $2
        color[$3] = ($2 == "I" ? "#f6b35b" : $4)
    }
    next
}
FILENAME == "links.Lepisosteus_oculatus.zebrafish.GRCz12tu.simple" {
    gene = $2
    sub(/^Lepisosteus_oculatus_/, "", gene)
    if (gene in alg) {
        print color[gene] "*" $3 "\t" $3 "\t" $2 "\t" $2 "\t" $5 "\t" $6
    }
}' gene_chains.tsv links.Lepisosteus_oculatus.zebrafish.GRCz12tu.simple > links.zebrafish.GRCz12tu.Lepisosteus_oculatus.HI_only.simple

awk -F'\t' '
FILENAME == "Lepisosteus_oculatus.bed" {
    gar[$4] = 1
    next
}
FILENAME == "human.GRCh38.p14.bed" {
    human[$4] = 1
    next
}
NR > 1 {
    if (($2 != "H" && $2 != "I") || $4 == "lightgrey" || $4 == "") {
        next
    }
    color = ($2 == "I" ? "#f6b35b" : $4)
    gene = $3
    gar_id = "Lepisosteus_oculatus_" gene
    human_id = "human.GRCh38.p14_" gene
    if ((gar_id in gar) && (human_id in human)) {
        print color "*" gar_id "\t" gar_id "\t" human_id "\t" human_id "\t1\t+"
    }
}' Lepisosteus_oculatus.bed human.GRCh38.p14.bed gene_chains.tsv > links.Lepisosteus_oculatus.human.GRCh38.p14.HI_only.simple

awk -F'\t' 'BEGIN {OFS = FS} NR == 1 {print; next} (($2 == "H" || $2 == "I") && $4 != "lightgrey" && $4 != "") {if ($2 == "I") $4 = "#f6b35b"; print}' gene_chains.tsv > gene_chains.HI_only.tsv

cat > layouts.gar_middle.HI_only <<'EOF'
# y, xstart, xend, rotation, color, label, va, bed
#------------------------------------------------------------
# track_labels	zebrafish	spotted_gar	human
0.90,	0.1,	0.96,	0,	black,	,	top,	zebrafish.GRCz12tu.bed
0.50,	0.1,	0.96,	0,	black,	,	bottom,	Lepisosteus_oculatus.bed
0.10,	0.1,	0.96,	0,	black,	,	bottom,	human.GRCh38.p14.bed

# edges
e, 0, 1, links.zebrafish.GRCz12tu.Lepisosteus_oculatus.HI_only.simple
e, 1, 2, links.Lepisosteus_oculatus.human.GRCh38.p14.HI_only.simple
EOF

python -m jcvi.graphics.karyotype seqids.gar_middle layouts.gar_middle.HI_only \
    --dpi 100 --figsize 12x10 --notex --basepair -o karyotype_gar_middle_HI_only.png

karyotype_legend \
    --gene-chains gene_chains.HI_only.tsv \
    --karyotype karyotype_gar_middle_HI_only.png \
    --layouts layouts.gar_middle.HI_only

echo "Wrote ${PLOT_DIR}/karyotype_gar_middle_HI_only.png"
