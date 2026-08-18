# Hobrac Genome Comparisons

This directory sets up Hobrac comparisons for spotted gar, zebrafish, and human.

Hobrac is a reference-guided genome comparison workflow that combines whole-genome
minimap2 alignments with BUSCO-based conserved gene positions, then produces PAF
files, dotplots, and JCVI karyotype/synteny plots.

## Species And Assemblies

| species | taxid | assembly | source |
| --- | ---: | --- | --- |
| spotted gar | 7918 | `GCF_040954835.1_fLepOcu1.hap2` | already present in `GAR_genome_files/` |
| zebrafish | 7955 | `GCF_049306965.1_GRCz12tu` | NCBI RefSeq reference genome |
| human | 9606 | `GCF_000001405.40_GRCh38.p14` | NCBI RefSeq reference genome |

The focal spotted gar assembly is:

```text
GAR_genome_files/GCF_040954835.1_fLepOcu1.hap2_genomic.fna
```

## Quick Start

From the project root:

```bash
sbatch scripts/cross_species/hobrac/00_prepare_hobrac_inputs.sbatch
sbatch scripts/cross_species/hobrac/01_run_hobrac_gar_vs_zebrafish_human.sbatch
```

For all three pairwise comparisons:

```bash
sbatch scripts/cross_species/hobrac/02_run_hobrac_all_pairwise.sbatch
```

## Expected Outputs

Main output directory:

```text
GAR_Cross-species/hobrac/
```

Important files from each Hobrac run:

```text
aln/vs_*/aln.paf
aln/vs_*/dotplot.png
aln/busco_*/aln_busco.paf
aln/busco_*/dotplot_busco.png
synteny_plots/karyotype.png
synteny_plots/dotplots_grid.png
```

The PAF files can be uploaded to the Hobrac web visualizer:

```text
https://www.genoscope.cns.fr/lbgb/hobrac/
```

## Notes

- Fish-human nucleotide alignments are expected to be sparse and noisy. The BUSCO
  PAF and JCVI karyotype output will probably be the more interpretable part for
  gar-human and zebrafish-human comparisons.
- Hobrac requires Python >= 3.11. These scripts create a project-local conda
  environment if `hobrac` is not already on `PATH`.
- Containerized Hobrac runs require `TAXONKIT_DB`; `00_prepare_hobrac_inputs.sbatch`
  downloads and extracts NCBI `taxdump.tar.gz` for that.
