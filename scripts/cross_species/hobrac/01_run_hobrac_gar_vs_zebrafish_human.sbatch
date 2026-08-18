#!/bin/bash --login
#SBATCH --job-name=hobrac_gar_refs
#SBATCH --output=/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_Cross-species/hobrac/logs/hobrac_gar_refs_%j.out
#SBATCH --error=/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_Cross-species/hobrac/logs/hobrac_gar_refs_%j.err
#SBATCH --time=96:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G

set -euo pipefail

PROJECT="/mnt/research/FishEvoDevoGeno/gar_multiomics"
WORKDIR="${PROJECT}/GAR_Cross-species/hobrac"
REFDIR="${WORKDIR}/references"
ENVDIR="${WORKDIR}/envs/hobrac"

GAR="${PROJECT}/GAR_genome_files/GCF_040954835.1_fLepOcu1.hap2_genomic.fna"
ZEBRAFISH="${REFDIR}/zebrafish.GRCz12tu.fna"
HUMAN="${REFDIR}/human.GRCh38.p14.fna"

mkdir -p "${WORKDIR}/logs" "${WORKDIR}/envs" "${WORKDIR}/runs"

echo "Job started: $(date)"
echo "Node: ${SLURM_NODELIST:-unknown}"

# Keep HPCC module Python packages from leaking into the conda env.
unset PYTHONPATH
unset PYTHONHOME
export PYTHONNOUSERSITE=1

if ! command -v hobrac >/dev/null 2>&1; then
    if ! command -v conda >/dev/null 2>&1 && [[ -s /mnt/home/zhouzeh2/anaconda3/etc/profile.d/conda.sh ]]; then
        source /mnt/home/zhouzeh2/anaconda3/etc/profile.d/conda.sh
    fi

    if ! command -v conda >/dev/null 2>&1; then
        echo "hobrac is not on PATH and conda is unavailable." >&2
        exit 1
    fi

    source "$(conda info --base)/etc/profile.d/conda.sh"
    if [[ ! -d "${ENVDIR}" ]]; then
        conda create -y -p "${ENVDIR}" python=3.11 pip
        conda activate "${ENVDIR}"
        pip install "git+https://github.com/Genoscope-LBGB/hobrac.git"
    else
        conda activate "${ENVDIR}"
    fi
fi

"${PROJECT}/scripts/cross_species/hobrac/patch_hobrac_dotplotrs_compat.sh" "${ENVDIR}"

for fasta in "${GAR}" "${ZEBRAFISH}" "${HUMAN}"; do
    if [[ ! -s "${fasta}" ]]; then
        echo "Missing FASTA: ${fasta}" >&2
        echo "Run scripts/cross_species/hobrac/00_prepare_hobrac_inputs.sbatch first." >&2
        exit 1
    fi
done

export TAXONKIT_DB="${WORKDIR}/taxonkit_db"
if [[ ! -s "${TAXONKIT_DB}/nodes.dmp" || ! -s "${TAXONKIT_DB}/names.dmp" ]]; then
    echo "Missing TAXONKIT_DB contents in ${TAXONKIT_DB}" >&2
    echo "Run scripts/cross_species/hobrac/00_prepare_hobrac_inputs.sbatch first." >&2
    exit 1
fi

export APPTAINER_CACHEDIR="${WORKDIR}/apptainer_cache"
export SINGULARITY_CACHEDIR="${WORKDIR}/singularity_cache"
mkdir -p "${APPTAINER_CACHEDIR}" "${SINGULARITY_CACHEDIR}"

hobrac \
    --assembly "${GAR}" \
    --name "Lepisosteus oculatus" \
    --taxid 7918 \
    --reference "${ZEBRAFISH}" \
    --reference "${HUMAN}" \
    --output "${WORKDIR}/runs/gar_vs_zebrafish_human" \
    --names "spotted_gar,zebrafish,human" \
    --use-singularity \
    --executor slurm \
    --busco-memory 128 \
    --minimap2-memory 256 \
    --busco-runtime 48 \
    --minimap2-runtime 72 \
    --color-bilaterian-alg \
    --rerun-incomplete

echo "Job finished: $(date)"
