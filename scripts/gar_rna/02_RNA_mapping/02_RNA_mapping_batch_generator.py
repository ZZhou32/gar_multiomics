import os

# ===== USER CONFIGURATION =====
input_dir = "/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_RNA_trim"
genome_index = "/mnt/research/FishEvoDevoGeno/raw_reads_4_tony/index_genome/fLepOcu1hap2"
output_dir = "/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_RNA_bam"
script_dir = "/mnt/research/FishEvoDevoGeno/gar_multiomics/scripts/gar_rna/02_RNA_mapping"

# ===== SETUP DIRECTORIES =====
os.makedirs(output_dir, exist_ok=True)
os.makedirs(script_dir, exist_ok=True)

# ===== GENERATE INDIVIDUAL SBATCH FILES =====
samples = [f for f in os.listdir(input_dir) if f.endswith("_1NOADAPTERR.fq.gz")]

for sample in samples:
    base = sample.replace("_1NOADAPTERR.fq.gz", "")
    R1 = os.path.join(input_dir, f"{base}_1NOADAPTERR.fq.gz")
    R2 = os.path.join(input_dir, f"{base}_2NOADAPTERR.fq.gz")
    sbatch_file = os.path.join(script_dir, f"{base}_RNA_mapping.sbatch")

    with open(sbatch_file, "w") as f:
        f.write(f"""#!/bin/bash --login
#SBATCH --job-name={base}_align
#SBATCH --output={output_dir}/out/{base}_%j.out
#SBATCH --error={output_dir}/out/{base}_%j.err
#SBATCH --time=10:00:00
#SBATCH --mem=16GB
#SBATCH --cpus-per-task=4

module purge
module load Bowtie2/2.5.1-GCC-12.3.0
module load SAMtools/1.18-GCC-12.3.0

echo "Processing sample: {base}"
bowtie2 --very-sensitive -x "{genome_index}" -1 "{R1}" -2 "{R2}" | \\
samtools view -u | samtools sort -o "{output_dir}/{base}_sorted.bam"
echo "Finished alignment for {base}"
""")
    print(f"Generated: {sbatch_file}")

# ===== GENERATE TRIGGER SBATCH FILE =====
trigger_file = os.path.join(script_dir, "submit_all.sbatch")
with open(trigger_file, "w") as f:
    f.write(f"""#!/bin/bash --login
#SBATCH --job-name=submit_all
#SBATCH --output={output_dir}/out/submit_all_%j.out
#SBATCH --error={script_dir}/out/submit_all_%j.err
#SBATCH --time=00:05:00
#SBATCH --mem=1G 

for job in {script_dir}/*RNA_mapping.sbatch; do
    if [[ "$job" != "{trigger_file}" ]]; then
        echo "Submitting $job"
        sbatch "$job"
    fi
done
echo "All jobs submitted!"
""")

print("\n=== Script generation complete ===")
print(f"Individual SBATCH files created in: {script_dir}/")
print(f"Trigger file created: {trigger_file}")
print(f"\nTo submit ALL jobs, run:\nsbatch {trigger_file}")
