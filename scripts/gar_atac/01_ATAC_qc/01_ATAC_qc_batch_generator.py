#!/usr/bin/env python3
import os
import re


def get_file_bases(folder_path):
    """
    Extract the base of the file name from all .fastq.gz / .fq.gz files
    in the specified folder.

    The base is defined as everything before '_R1...' or '_R2...'.

    Examples:
        Gar_ATAC_head_heart_30-31_R1.fastq.gz   -> Gar_ATAC_head_heart_30-31
        Gar_ATAC_head_heart_30-31_R1_001.fastq.gz -> Gar_ATAC_head_heart_30-31
    """
    file_bases = set()  # Use a set to avoid duplicates

    # Matches *_R1.fastq.gz, *_R2.fastq.gz, *_R1_001.fastq.gz, *_R2_001.fq.gz, etc.
    pattern = re.compile(r"(.+)_R[12](?:_001)?\.f(?:ast)?q\.gz$")

    print(f"Scanning folder: {folder_path}")

    for file_name in os.listdir(folder_path):
        print(f"  Found file: {file_name}")
        match = pattern.match(file_name)
        if match:
            base = match.group(1)
            print(f"    -> matched base: {base}")
            file_bases.add(base)
        else:
            print(f"    -> no match")

    print(f"Total unique bases found: {len(file_bases)}")
    return file_bases


def generate_batch_files_and_master(folder_path, batch_folder, trim_folder):
    """
    Generate individual batch files for each base name and a master batch file to submit them.
    """
    file_bases = get_file_bases(folder_path)

    # Ensure the output folder exists
    os.makedirs(batch_folder, exist_ok=True)

    master_batch_path = os.path.join(batch_folder, "master_qc.sb")
    with open(master_batch_path, "w") as master_batch_file:
        # Always writes at least this header
        master_batch_file.write("#!/bin/bash --login\n\n")

        for base in file_bases:
            batch_file_name = os.path.join(batch_folder, f"{base}.sb")

            batch_content = f"""#!/bin/bash --login

#SBATCH --job-name=01_ATAC_qc
#SBATCH --nodes=8
#SBATCH --ntasks-per-node=6
#SBATCH --cpus-per-task=4
#SBATCH --mem=24GB
#SBATCH --time=04:00:00
#SBATCH --output=/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_ATAC_qc/out/%x-%j.SLURMout

INPUT_DIR="{folder_path}"
OUTPUT_DIR="{trim_folder}"

in1="${{INPUT_DIR}}/{base}_R1.fastq.gz"
in2="${{INPUT_DIR}}/{base}_R2.fastq.gz"
out1="${{OUTPUT_DIR}}/{base}_R1clean.fq"
out2="${{OUTPUT_DIR}}/{base}_R2clean.fq"
outs="${{OUTPUT_DIR}}/{base}_se_bbtrimmed.fq"

module purge
module load BBMap/39.01-GCC-12.3.0

bash bbduk.sh \\
    in1="$in1" \\
    in2="$in2" \\
    out1="$out1" \\
    out2="$out2" \\
    outs="$outs" \\
    ref=/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_genome_files/adapter_contamination_sequences.fa \\
    ktrim=r minlength=25
"""

            with open(batch_file_name, "w") as batch_file:
                batch_file.write(batch_content)

            # IMPORTANT: use batch_folder here, not an undefined variable
            master_batch_file.write(f"sbatch {os.path.join(batch_folder, os.path.basename(batch_file_name))}\n")

    print(f"Generated {len(file_bases)} batch files and master_qc.sb in {batch_folder}")


# Example usage
folder_path = "/mnt/research/FishEvoDevoGeno/raw_reads_4_tony/ATAC"
batch_output_folder = "/mnt/research/FishEvoDevoGeno/gar_multiomics/scripts/gar_atac/01_ATAC_qc"
qc_output_folder = "/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_ATAC_qc"

generate_batch_files_and_master(folder_path, batch_output_folder, qc_output_folder)
