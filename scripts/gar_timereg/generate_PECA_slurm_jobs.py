#!/usr/bin/env python3
#python3 /mnt/research/FishEvoDevoGeno/gar_multiomics/scripts/gar_timereg/generate_PECA_slurm_jobs.py 
from pathlib import Path

# Change these variables manually if needed.
PECA_ROOT = Path("/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_TimeReg/PECA-master")
INPUT_DIR = Path("/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_TimeReg/input")
JOB_DIR = Path("/mnt/research/FishEvoDevoGeno/gar_multiomics/scripts/gar_timereg")
OUT_DIR = Path("/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_TimeReg/out")
SAMPLE_LIST_FILE = JOB_DIR / "gar_whole_embryo_sample_names.txt"
SBATCH_FILE = JOB_DIR / "run_PECA_withoutENCODE.sb"
GENOME = "/mnt/research/FishEvoDevoGeno/gar_multiomics/GAR_genome_files/GCF_040954835.1_fLepOcu1.hap2_genomic.fna"  # Change this to the genome name expected by PECA_withoutENCODE.sh
TIME = "48:00:00"
CPUS = 8
MEM = "64G"
MAIL_USER = "zhouzeh2@msu.edu"

SBATCH_TEMPLATE = """#!/usr/bin/env bash
#SBATCH --job-name=PECA_withoutENCODE
#SBATCH --output={out_dir}/PECA_withoutENCODE_%j.out
#SBATCH --error={out_dir}/PECA_withoutENCODE_%j.err
#SBATCH --time={time}
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task={cpus}
#SBATCH --mem={mem}
#SBATCH --mail-user={mail_user}
#SBATCH --mail-type=END,FAIL

set -euo pipefail

cd {peca_root}
sh PECA_withoutENCODE.sh {sample_list_file} {genome}
"""


def write_sample_list(sample_names):
    JOB_DIR.mkdir(parents=True, exist_ok=True)
    SAMPLE_LIST_FILE.write_text("\n".join(sample_names) + "\n")
    print(f"Wrote sample list to {SAMPLE_LIST_FILE}")


def write_sbatch():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    contents = SBATCH_TEMPLATE.format(
        out_dir=OUT_DIR,
        time=TIME,
        cpus=CPUS,
        mem=MEM,
        mail_user=MAIL_USER,
        peca_root=PECA_ROOT,
        sample_list_file=SAMPLE_LIST_FILE,
        genome=GENOME,
    )
    SBATCH_FILE.write_text(contents)
    SBATCH_FILE.chmod(0o755)
    print(f"Created SBATCH file {SBATCH_FILE}")


def main() -> None:
    if not INPUT_DIR.exists():
        raise SystemExit(f"Input directory does not exist: {INPUT_DIR}")

    sample_files = sorted(INPUT_DIR.glob("*.txt"))
    if not sample_files:
        raise SystemExit(f"No .txt sample files found in {INPUT_DIR}")

    sample_names = [p.stem for p in sample_files]
    write_sample_list(sample_names)
    write_sbatch()
    print(f"Generated one SLURM job script and sample list for {len(sample_names)} samples")


if __name__ == "__main__":
    main()
