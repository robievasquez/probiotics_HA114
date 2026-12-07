# HA-114 Mouse Microbiome and Metabolomics Analysis
# FMT Donors 16S amplicon analysis

## Introduction

This repository contains scripts for analyzing mouse microbiome, microbial
pathway and CAZyme, and metabolomics data in the HA-114 study. It also includes
analyses of FMT donor microbiome data (diversity analyses and differential abundance). The scripts produce statistical results
and figures for the study.

## Repository Structure

### Microbiome and TCAM

- [`1_1_clean_microbiome.R`](1_1_clean_microbiome.R): Processes metadata and
  species abundance data.
- [`1_2_beta_diversity.R`](1_2_beta_diversity.R): Analyzes beta diversity.
- [`1_3_differential_abundance.R`](1_3_differential_abundance.R): Tests
  differential microbial abundance using LinDA.
- [`1_4_L_rhamnosus_abundance.R`](1_4_L_rhamnosus_abundance.R): Plots
  *L. rhamnosus* abundance over time.
- [`1_5_tcam_prep.R`](1_5_tcam_prep.R): Prepares imputed data for TCAM.
- [`1_6_tcam.py`](1_6_tcam.py): Runs TCAM and exports scores, loadings,
  plots, and permutation results.
- [`1_7_tcam_plots.R`](1_7_tcam_plots.R): Visualizes TCAM results and
  selected microbial abundances.

### Pathways and CAZymes

- [`2_1_pathways.R`](2_1_pathways.R): Processes pathway data and tests
  differential abundance.
- [`2_2_cazymes.R`](2_2_cazymes.R): Analyzes CAZyme diversity and abundance.

### Metabolomics and Multi-omics

- [`3_1_metabolites_feces.R`](3_1_metabolites_feces.R): Analyzes fecal
  metabolite profiles.
- [`3_2_metabolites_serum.R`](3_2_metabolites_serum.R): Analyzes serum
  metabolite profiles.
- [`3_3_multiomics_analysis.R`](3_3_multiomics_analysis.R): Builds
  correlation networks and modules across omics data.
- [`3_4_correlation_metabolites.R`](3_4_correlation_metabolites.R): Examines
  associations between microbes and metabolites.

### FMT Donor Microbiome

- [`4_1_fmt_donor_beta_diversity.R`](4_1_fmt_donor_beta_diversity.R):
  Analyzes donor beta diversity.
- [`4_2_fmt_donor_alpha_diversity.R`](4_2_fmt_donor_alpha_diversity.R):
  Analyzes donor alpha diversity.
- [`4_3_fmt_donor_differential_abundance.R`](4_3_fmt_donor_differential_abundance.R):
  Tests differential abundance in donor samples.

### Outputs

Scripts write tables and figures primarily to `r_out/`,
`r_out_metabolites_feces/`, and `r_out_metabolites_serum/`. The FMT donor
scripts also write to `../r_out/`.

## Metagenomic Preprocessing

The metagenomic pipeline was run with the following command and parameters:

```sh
nextflow run /home/robie.vasquez/.nextflow/assets/barbarahelena/metagenomicspipeline -profile singularity \
  -w /scratch/${SLURM_JOB_ID} \
  --input samplesheet.csv \
  --genome mm10 \
  --subsamplelevel 1000000 \
  --skip_kraken false \
  --skip_humann false \
  --outdir nf_out \
  -c nf.config \
  -resume
```

The pipeline path and scratch directory are specific to the original SLURM
environment.

## 16S Amplicon Preprocessing

The 16S data were processed with nf-core/ampliseq using:

```sh
nextflow run nf-core/ampliseq \
  -r 2.18.0 \
  -profile singularity \
  -c nf-core.config \
  --input "samplesheet.csv" \
  --metadata "metadata.tsv" \
  --outdir "outres" \
  --binned_quality "2,9,23,38" \
  --FW_primer "TCGTCGGCAGCGTCAGATGTGTATAAGAGACAGGTGCCAGCMGCCGCGGTAA" \
  --RV_primer "GTCTCGTGGGCTCGGAGATGTGTATAAGAGACAGGGACTACHVGGGTWTCTAAT" \
  --exclude_taxa mitochondria,chloroplast \
  --seed 123 \
  -resume
```

## Requirements

### Environment

Dependencies are managed with [Pixi](https://pixi.sh). The environment targets
Apple Silicon macOS (`osx-arm64`). From this directory, set it up with:

```sh
pixi config set --local detached-environments true
pixi install --locked
pixi run install-bioc-data
```

The local Pixi setting places the environment outside the project directory.
This avoids an R launcher failure caused by spaces in the project path. Its
cache location must also have no spaces.

`install-bioc-data` downloads the Bioconductor GenomeInfoDbData package needed
by phyloseq. Repeat it if the Pixi environment is recreated. Pixi skips the
Bioconda post-link installer by default, so `pixi install` alone is not enough.

The lock file records the resolved package versions. The Pixi R and package
versions may differ from an existing R installation. In particular, this
environment uses MicrobiomeStat 1.2 and mixOmics 6.30.0; verify scientific
results before using regenerated outputs.

### Running scripts

Run individual scripts from this directory, for example:

```sh
pixi run --locked Rscript 1_1_clean_microbiome.R
pixi run --locked python 1_6_tcam.py
```

Scripts require their input data and sometimes outputs from earlier scripts.
For example, TCAM preparation must produce
`r_out/imputed_microbiome_data.csv` before the Python TCAM script runs.
Some input paths point outside this directory; inspect each script before
running it. Analyses can overwrite existing results.

## Code and Data

The TCAM workflow was adapted from the
[sexdifferences_als repository](https://github.com/barbarahelena/sexdifferences_als).
The scripts expect local input files, including files outside this directory;
their presence and availability should be checked before running an analysis.
