# GAR TimeReg pipeline

This folder contains GAR-specific helper scripts for preparing and running the PECA/TimeReg workflow.

## Overview

The basic flow is:

1. `01_prep.sh` - convert GAR stage TPM matrix into PECA gene expression `.txt` files.
2. `make_TFName_gar_from_humanTF.R` - derive the GAR TF name list from the human TF list and GAR gene IDs.
3. `make_CRInfo_gar_from_humanCRInfo.py` - translate the shipped human CR prior into `CRInfo_gar.mat` for GAR PECA runs.
4. `generate_gar_promoter_bed.py` - build a GAR promoter BED file from GTF file.
5. `generate_genome_100k_windows.sh` - generate 100 kb genome windows from a chromosome sizes file.
6. `02_run_PECA_withoutENCODE.sb` or `run_PECA_withoutENCODE.sb` - submit the PECA without ENCODE job using the GAR wrapper.
7. `03_run_gar_timereg.sb` - submit the TimeReg analysis once PECA results exist.
8. `jaccard_neighboring_modules.py` - compute neighboring-stage module similarity from TimeReg `*_module*_Target.txt` files.

## Required files and directories

- `gar_whole_embryo_sample_names.txt` - sample names used by PECA.
- `generate_PECA_slurm_jobs.py` - optional generator for a PECA SLURM job script.
- `generate_gar_promoter_bed.py` - create GAR promoter BED from HOMER annotated TSV.
- `generate_genome_100k_windows.sh` - create `genome_100k_gar.bed` from a chromosome sizes file.
- `make_TFName_gar_from_humanTF.R` - create `TFName_gar.txt` from `TFName_human.txt` and filtered GAR gene IDs.
- `make_CRInfo_gar_from_humanCRInfo.py` - create `CRInfo_gar.mat` by mapping `CRInfo_human.mat` onto the GAR TF list.

## Recommended execution order

1. Run `01_prep.sh <tpm_csv>` to generate PECA input `.txt` files in `GAR_TimeReg/input`.
2. Run `make_TFName_gar_from_humanTF.R` to generate `TFName_gar.txt`.
3. Run `make_CRInfo_gar_from_humanCRInfo.py` to generate `CRInfo_gar.mat`.
4. Run `generate_gar_promoter_bed.py` with HOMER annotated BED output to generate `gar_promoter_Corces.bed`.
5. Run `generate_genome_100k_windows.sh` on the GAR chromosome sizes file to create `genome_100k_gar.bed`.
6. Submit `02_run_PECA_withoutENCODE.sb` (or `run_PECA_withoutENCODE.sb`) to execute `PECA_gar_version.sh`.
7. Submit `03_run_gar_timereg.sb` to run the TimeReg analysis after PECA completes.

## Module Jaccard example

This example computes Jaccard similarity between modules in neighboring stages
using the specifically expressed genes in each `*_module*_Target.txt` file and
draws a figure similar to the module-transition example:

```bash
python3 scripts/gar_timereg/jaccard_neighboring_modules.py \
  GAR_TimeReg/output \
  --sample-order-file GAR_TimeReg/TimeReg/input_gar_timereg/sample_trs_info_gar.txt \
  --strip-prefix gar_whole_embryo_ \
  --output-tsv GAR_TimeReg/output/neighbor_module_jaccard.tsv \
  --plot GAR_TimeReg/output/neighbor_module_jaccard.png
```

Useful filters:

- `--top-n 100` keeps only the top 100 module genes per file.
- `--min-specificity 5` keeps only genes with `Specifcity_score >= 5`.
- `--max-pvalue 0.01` keeps only genes with `P-value <= 0.01`.

## Notes

- `PECA_gar_version.sh` expects `PECA_master/Data/input` to contain GAR input files and promoter/genome window files.
- `prior_calculation.m` now defaults to `gar` for `speciesFullStr` and requires `SampleNameFile` in the PECA working directory.
- `03_run_gar_timereg.sb` runs `run_TCRA_gar.m`, which depends on `TimeReg/input_gar_timereg/` and the `GAR_TimeReg/output` directory.

## Troubleshooting

- If `prior_calculation.m` cannot find `TFName_gar.txt`, confirm that `TFName_gar.txt` exists under `GAR_TimeReg/PECA-master/Data`.
- If `PECA_gar_version.sh` fails because `SampleNameFile` is missing, the current wrapper now writes it automatically.
- If `run_TCRA_gar.m` fails on `corr`, the MATLAB Statistics Toolbox may be missing.
