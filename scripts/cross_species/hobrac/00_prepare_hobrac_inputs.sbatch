#!/bin/bash --login
#SBATCH --job-name=hobrac_prep_inputs
#SBATCH --output=/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_Cross-species/hobrac/logs/hobrac_prep_inputs_%j.out
#SBATCH --error=/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_Cross-species/hobrac/logs/hobrac_prep_inputs_%j.err
#SBATCH --time=08:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G

set -euo pipefail

PROJECT="/mnt/research/FishEvoDevoGeno/gar_multiomics"
OUTDIR="${PROJECT}/GAR_Cross-species/hobrac"
REFDIR="${OUTDIR}/references"
TAXONKIT_DB="${OUTDIR}/taxonkit_db"

mkdir -p "${OUTDIR}/logs" "${REFDIR}" "${TAXONKIT_DB}"

echo "Job started: $(date)"
echo "Node: ${SLURM_NODELIST:-unknown}"

download_if_missing() {
    local url="$1"
    local dest="$2"

    if [[ -s "${dest}" ]]; then
        echo "Found existing file: ${dest}"
        return 0
    fi

    echo "Downloading ${url}"
    wget -c -O "${dest}" "${url}"
}

extract_if_missing() {
    local gz="$1"
    local fa="${gz%.gz}"

    if [[ -s "${fa}" ]]; then
        echo "Found existing FASTA: ${fa}"
        return 0
    fi

    echo "Extracting ${gz}"
    gzip -cd "${gz}" > "${fa}"
}

download_if_missing \
    "https://ftp.ncbi.nih.gov/pub/taxonomy/taxdump.tar.gz" \
    "${OUTDIR}/taxdump.tar.gz"

if [[ ! -s "${TAXONKIT_DB}/nodes.dmp" || ! -s "${TAXONKIT_DB}/names.dmp" ]]; then
    echo "Extracting NCBI taxdump to ${TAXONKIT_DB}"
    tar -xzf "${OUTDIR}/taxdump.tar.gz" -C "${TAXONKIT_DB}"
fi

download_if_missing \
    "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/049/306/965/GCF_049306965.1_GRCz12tu/GCF_049306965.1_GRCz12tu_genomic.fna.gz" \
    "${REFDIR}/GCF_049306965.1_GRCz12tu_genomic.fna.gz"
extract_if_missing "${REFDIR}/GCF_049306965.1_GRCz12tu_genomic.fna.gz"

download_if_missing \
    "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/405/GCF_000001405.40_GRCh38.p14/GCF_000001405.40_GRCh38.p14_genomic.fna.gz" \
    "${REFDIR}/GCF_000001405.40_GRCh38.p14_genomic.fna.gz"
extract_if_missing "${REFDIR}/GCF_000001405.40_GRCh38.p14_genomic.fna.gz"

ln -sf "${REFDIR}/GCF_049306965.1_GRCz12tu_genomic.fna" "${REFDIR}/zebrafish.GRCz12tu.fna"
ln -sf "${REFDIR}/GCF_000001405.40_GRCh38.p14_genomic.fna" "${REFDIR}/human.GRCh38.p14.fna"

echo "Prepared references:"
ls -lh "${REFDIR}"/*.fna
echo "Prepared TAXONKIT_DB=${TAXONKIT_DB}"
echo "Job finished: $(date)"
