#!/bin/bash --login
#SBATCH --job-name=submit_all
#SBATCH --output=/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_RNA_bam/out/submit_all_%j.out
#SBATCH --error=/mnt/research/FishEvoDevoGeno/gar_multiomics/scripts/gar_rna/02_RNA_mapping/out/submit_all_%j.err
#SBATCH --time=00:05:00
#SBATCH --mem=1G 

for job in /mnt/research/FishEvoDevoGeno/gar_multiomics/scripts/gar_rna/02_RNA_mapping/*RNA_mapping.sbatch; do
    if [[ "$job" != "/mnt/research/FishEvoDevoGeno/gar_multiomics/scripts/gar_rna/02_RNA_mapping/submit_all.sbatch" ]]; then
        echo "Submitting $job"
        sbatch "$job"
    fi
done
echo "All jobs submitted!"
