# sc-eQTL Atlas | Developing Human Brain

> **A single-nucleus eQTL atlas of the prenatal human cerebral cortex**  
> Cardiff University · Division of Psychological Medicine and Clinical Neurosciences  
> Manuscript in review · 2026

[![Docs](https://github.com/Dazcam/eQTL_study_2025/actions/workflows/publish.yml/badge.svg)](https://dazcam.github.io/eQTL_study_2025/)
[![License: CC BY 4.0](https://img.shields.io/badge/License-CC%20BY%204.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)
[![Snakemake](https://img.shields.io/badge/snakemake-9.16.2-brightgreen)](https://snakemake.readthedocs.io)
[![Platform](https://img.shields.io/badge/platform-SLURM%20HPC-blue)](https://slurm.schedmd.com/)

## What this is

Single-nucleus RNA sequencing and genome-wide genotyping were performed on developing cerebral cortex from 134 unrelated donors to generate a cell-type-resolved eQTL atlas of the prenatal human brain. This repository contains the 19 Snakemake pipelines used to process ~3 TB of raw data, from raw reads to the manuscript figures, tables and shared data.

## Pipeline overview

The pipelines run in order on a SLURM HPC cluster, using conda environments and Apptainer containers. Each pipeline is switched on by its `include:` line in `workflow/Snakefile`.

| # | Stage | Tools |
| :---: | :--- | :--- |
| 00 | Setup: containers, envs, tools, references, GWAS, public data | Snakemake, conda, Apptainer |
| 01 | snRNA-seq alignment | Parse Biosciences split-pipe v1.3.1 |
| 02 | snRNA-seq QC, clustering, annotation, pseudobulk | Scanpy, Harmony, Jupyter |
| 03 | Genotype QC: pre-imputation | PLINK, GenotypeQCtoHRC, bcftools |
| 04 | Genotype QC: post-imputation | bcftools, PLINK |
| 05 | cis-eQTL mapping | tensorQTL |
| 06 | Pseudotime and per-bin eQTL mapping | Palantir, tensorQTL |
| 07 | eQTL replication (single-cell) and ATAC enrichment | π₁, custom R |
| 08 | eQTL replication (bulk) and isoform comparison | custom R |
| 09 | GWAS standardisation and liftover | liftOver, LDSC munge |
| 10 | Fine-mapping | susieR |
| 11 | Heritability enrichment | S-LDSR |
| 12 | Pleiotropy testing | SMR and HEIDI |
| 13 | TWAS weights | FUSION |
| 14 | Causal TWAS | cTWAS |
| 15 | eQTL sharing and specificity | PLINK clumping, custom R |
| 16 | Manuscript tables | R |
| 17 | Manuscript figures | R, Python |
| 18 | Data sharing | R, bcftools |

Documentation for each pipeline is on the **[docs site](https://dazcam.github.io/eQTL_study_2025/)**.

## App

A fully client-side interactive app to query the eQTL permutation results is available at the **[eQTL Browser](https://dazcam.github.io/eQTL_study_2025/eqtl-browser/)**. (Note that only `autoload from repo` function and data for `Glu-UL` are available until publication.)

## Repository structure

```
.
├── config/          # config.yaml, SLURM profile, sample lists and FASTQ manifests
├── workflow/
│   ├── Snakefile    # Entry point; one include line per pipeline
│   ├── snakemake.sh # Launch wrapper
│   ├── rules/       # 19 rule files (00–18) and common.smk
│   ├── scripts/     # R, Python, shell scripts and report Rmds
│   ├── envs/        # Conda environment definitions
│   └── test/        # testthat and pytest unit tests
├── pipelines/       # Quarto docs pages, one per pipeline
├── resources/       # Containers, tools, references (untracked except sample sheets)
├── results/         # Pipeline outputs (untracked)
└── eqtl-browser/    # Interactive eQTL browser (static HTML)
```

## Quickstart

### Prerequisites

| Requirement | Version |
| :--- | :--- |
| Snakemake | 9.16.2 |
| Miniforge (conda) | any |
| Apptainer | 1.5.4 |
| SLURM | any |
| Lmod environment modules | any |
| Python | 3.12 |

See the **[Setup page](https://dazcam.github.io/eQTL_study_2025/setup.html)** for full installation instructions, data access, and environment configuration.

### Run

Edit `config/config.yaml` and `config/profile/config.yaml` for your cluster, then run pipeline 00 first. To run a pipeline, uncomment its `include:` line in `workflow/Snakefile`, then:

```bash
git clone https://github.com/Dazcam/eQTL_study_2025.git
cd eQTL_study_2025/workflow
snakemake -np --profile ../config/profile/
./snakemake.sh
```

## Data access

| Resource | Location |
| :--- | :--- |
| Raw snRNA-seq data | *Available on request pending publication* |
| Imputed genotypes | *Available on request pending publication* |
| eQTL summary statistics | *To be deposited on publication* |
| TWAS weights | *To be deposited on publication* |

## Citation

> Manuscript preprint is available on [Research Square](https://www.researchsquare.com/article/rs-9011993/v1).

## Funding

> This work was funded by Medical Research Council / UK Research and Innovation project grant ([MR/Y003756/1](https://gtr.ukri.org/projects?ref=MR%2FY003756%2F1)).

## Licence & copyright

Code in this repository is released under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).  
© 2025–2026 Cardiff University. See [LICENCE.md](LICENCE.md) for details.
