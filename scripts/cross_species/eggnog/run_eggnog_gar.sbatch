#!/bin/bash --login
#SBATCH --job-name=gar-eggnog
#SBATCH --cpus-per-task=16
#SBATCH --mem=80G
#SBATCH --time=24:00:00
#SBATCH --output=slurm_logs/gar-eggnog_%j.out
#SBATCH --error=slurm_logs/gar-eggnog_%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=zhouzeh2@msu.edu

set -euo pipefail

module purge
module load Miniforge3

source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate eggnog_mapper

BASE=/mnt/research/FishEvoDevoGeno/gar_multiomics/scripts/cross_species/eggnog
DB=${BASE}/db
OUT=/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_Cross-species/eggnog/output
TMP=${BASE}/tmp
INPUT=/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_genome_files/GCF_040954835.1_fLepOcu1.hap2_protein.faa

mkdir -p "${OUT}" "${TMP}" "${BASE}/slurm_logs"

export EGGNOG_DATA_DIR="${DB}"

echo "Starting eggNOG-mapper"
date

which emapper.py
emapper.py --version

emapper.py \
  -i "${INPUT}" \
  --itype proteins \
  -m diamond \
  --data_dir "${DB}" \
  --cpu "${SLURM_CPUS_PER_TASK}" \
  -o gar_eggnog \
  --output_dir "${OUT}" \
  --temp_dir "${TMP}" \
  --override

echo "Finished eggNOG-mapper"
date