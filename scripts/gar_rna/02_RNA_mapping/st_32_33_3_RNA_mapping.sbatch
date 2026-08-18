#!/bin/bash --login
#SBATCH --job-name=st_32_33_3_align
#SBATCH --output=/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_RNA_bam/out/st_32_33_3_%j.out
#SBATCH --error=/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_RNA_bam/out/st_32_33_3_%j.err
#SBATCH --time=10:00:00
#SBATCH --mem=16GB
#SBATCH --cpus-per-task=4

module purge
module load Bowtie2/2.5.1-GCC-12.3.0
module load SAMtools/1.18-GCC-12.3.0

echo "Processing sample: st_32_33_3"
bowtie2 --very-sensitive -x "/mnt/research/FishEvoDevoGeno/raw_reads_4_tony/index_genome/fLepOcu1hap2" -1 "/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_RNA_trim/st_32_33_3_1NOADAPTERR.fq.gz" -2 "/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_RNA_trim/st_32_33_3_2NOADAPTERR.fq.gz" | \
samtools view -u | samtools sort -o "/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_RNA_bam/st_32_33_3_sorted.bam"
echo "Finished alignment for st_32_33_3"
