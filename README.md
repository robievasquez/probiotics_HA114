# HA-114 Mouse Microbiome and Metabolomics Analysis

# FMT Donors 16S amplicon analysis

## Introduction

This repository contains scripts for analyzing mouse microbiome, microbial
pathway and CAZyme, and metabolomics data in the HA-114 study. It also includes
analyses of FMT donor microbiome data (diversity analyses and differential abundance). The scripts produce statistical results
and figures for the study.

## Repository Structure

Each script produces the figures and tables listed next to it. Run the scripts
in numerical order; later scripts use outputs of earlier ones.

### Microbiome and TCAM

| Script                                                          | Manuscript                                                                                                                       |
| --------------------------------------------------------------- | -------------------------------------------------------------------------------------------------------------------------------- |
| [`1_1_clean_microbiome.R`](1_1_clean_microbiome.R)             | Prepares metadata and species abundances (input for all 1_x, 2_x and 3_x scripts)                                                |
| [`1_2_beta_diversity.R`](1_2_beta_diversity.R)                 | Supplementary Fig. 16 (Bray-Curtis PCoA, PERMANOVA per week)                                                                     |
| [`1_3_differential_abundance.R`](1_3_differential_abundance.R) | Supplementary Fig. 17 (LinDA HA-114 vs water, weeks 14 and 21); Supplementary Fig. 20 (LinDA within HA-114, weeks 14/21/28 vs 5) |
| [`1_4_L_rhamnosus_abundance.R`](1_4_L_rhamnosus_abundance.R)   | Figure 5E (*L. rhamnosus* abundance)                                                                                           |
| [`1_5_tcam_prep.R`](1_5_tcam_prep.R)                           | Prepares the TCAM input (weeks 5, 14, 21)                                                                                        |
| [`1_6_tcam.py`](1_6_tcam.py)                                   | Runs TCAM and exports scores and loadings                                                                                        |
| [`1_7_tcam_plots.R`](1_7_tcam_plots.R)                         | Figure 5F (TCAM, PERMANOVA), Figure 5G (F1 loadings), Supplementary Fig. 15 (abundance over time)                                |
| [`1_8_bacteroides_lineplots.R`](1_8_bacteroides_lineplots.R)   | Line plots of *Bacteroides* spp. abundance over time in both treatment groups (`r_out/bacteroides/`)                             |

### Pathways and CAZymes

| Script                              | Manuscript                                                                                                                             |
| ----------------------------------- | -------------------------------------------------------------------------------------------------------------------------------------- |
| [`2_1_pathways.R`](2_1_pathways.R) | Figure 5H (LinDA pathways, weeks 5, 14, 21)                                                                                            |
| [`2_2_cazymes.R`](2_2_cazymes.R)   | Supplementary Fig. 18 (CAZyme PCoA, LinDA CAZymes - unfiltered data), Figure 5I and Supplementary Table 5 (LinDA CAZymes), Supplementary Fig. 19 (GH106 over time) |

### Metabolomics and Multi-omics

Metabolomics compares HA-114-treated mice at week 28 (F1-F8, S1-S8; same mice
as metagenomic samples L25-L32) with water-treated mice at week 21 (F9-F16,
S9-S16; L49-L56).

| Script                                                            | Manuscript                                                                                  |
| ----------------------------------------------------------------- | ------------------------------------------------------------------------------------------- |
| [`3_1_metabolites_feces.R`](3_1_metabolites_feces.R)             | Figure 6A-B, Supplementary Fig. 21, Supplementary Table 6                                   |
| [`3_2_metabolites_serum.R`](3_2_metabolites_serum.R)             | Figure 6C-D, Supplementary Fig. 22, Supplementary Table 7                                   |
| [`3_3_multiomics_analysis.R`](3_3_multiomics_analysis.R)         | Supplementary Figs. 24-25 (correlation networks and modules)                                |
| [`3_4_correlation_metabolites.R`](3_4_correlation_metabolites.R) | Figure 6E-F, Supplementary Fig. 23 (microbe-metabolite correlations within HA-114, week 28) |

### FMT Donor Microbiome (16S)

| Script                                                                              | Manuscript                                                            |
| ----------------------------------------------------------------------------------- | --------------------------------------------------------------------- |
| [`4_1_fmt_donor_beta_diversity.R`](4_1_fmt_donor_beta_diversity.R)                 | Figure 3A-D (Bray-Curtis PCoA, PERMANOVA, Genotype x Sex interaction) |
| [`4_2_fmt_donor_alpha_diversity.R`](4_2_fmt_donor_alpha_diversity.R)               | Supplementary Fig. 8 (Shannon index)                                  |
| [`4_3_fmt_donor_differential_abundance.R`](4_3_fmt_donor_differential_abundance.R) | Figure 3E-F (LinDA genotype and sex within TDP43)                     |

All three scripts use the ampliseq run with SILVA taxonomy: 4_1 and 4_2 its
QIIME 2 diversity outputs (`data/qiime2_silva`, rarefied to 15,427 reads), 4_3
its phyloseq object (`data/dada2_phyloseq_silva.rds`). The PERMANOVAs are
seeded and use 9,999 permutations.

### Input data

The data are not part of this repository. The scripts expect them in `data/`:

```
data/
├── metadata.csv                            # sample metadata (metagenomics)
├── combined_brackenoutput.txt              # Bracken species abundances
├── pathway_abundance_cpm_unstratified.txt  # HUMAnN pathways (CPM)
├── families_cpm_table.tsv                  # Cayman CAZyme families (CPM)
├── sample_statistics.tsv                   # Cayman read statistics
├── metabolomics_feces/                     # metabolomics_feces.RDS, metadata_feces.RDS
├── metabolomics_serum/                     # metabolomics_serum.RDS, metadata.RDS
├── dada2_phyloseq_silva.rds                # FMT donors: ampliseq phyloseq object (SILVA taxonomy)
├── qiime2_silva/                           # FMT donors: ampliseq QIIME 2 output of the same run
│   └── diversity/                          # core metrics (rarefied to 15,427 reads)
└── data_2/
    └── metadata_16s.tsv                    # FMT donor sample metadata
```

The metabolomics RDS files are already median-normalized, with non-detects
replaced by 1/20 of the smallest positive value, and log10-transformed. If the
raw CMRF exports (`data_metabolites_*.xlsx`, `meta_metabolites_*.xlsx`) are
placed in the same folders, 3_1 and 3_2 redo these steps from the raw data.

### Outputs

Scripts write tables and figures to `r_out/` (FMT donor results in
`r_out/fmt_donor/`), `r_out_metabolites_feces/`, `r_out_metabolites_serum/` and
`r_out_multiomics/`. Each script creates the folders it needs.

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

The analyses use a run with taxonomy assigned against the SILVA reference
database (`dada2_phyloseq_silva.rds` and `qiime2_silva/`).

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

Run the scripts in numerical order: later scripts use outputs of earlier ones
(for example, `1_5_tcam_prep.R` writes `r_out/tcam_input.csv` for
`1_6_tcam.py`). Analyses overwrite existing results.

## Code and Data

The TCAM workflow was adapted from the
[sexdifferences_als repository](https://github.com/barbarahelena/sexdifferences_als).
The scripts expect the input files in `data/` (see [Input data](#input-data)).
