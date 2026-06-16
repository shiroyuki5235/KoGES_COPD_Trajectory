# KoGES PRISm-COPD longitudinal spirometric trajectory analysis code

## Overview

This repository contains the v1.0.0 public R analysis workflow for the KoGES PRISm-COPD longitudinal spirometry trajectory project.

The public code version is path-anonymized. It does not contain personal computer paths, institutional working directories, cloud-sync paths, raw KoGES data, participant identifiers, or generated participant-level outputs. By default, scripts run from the repository root and use `data/` for local inputs and `results/koges_prism_copd_trajectory_v1_0_0/` for generated outputs. These folders are ignored by Git.

The workflow reproduces the article-aligned analysis logic for:

1. AS01-AS07 spirometric classification as Normal, PRISm, or COPD;
2. rule-based monotone target-trajectory construction from baseline normal spirometry;
3. medication-free baseline restriction using a configurable baseline medication-history field;
4. aggregate trajectory distribution and longitudinal spirometry summaries;
5. baseline descriptive comparisons across trajectory groups;
6. multivariable logistic regression comparing the COPD trajectory group with normal maintainers; and
7. article-style figures for individual trajectories and population spirometric distributions.

Raw KoGES participant-level data and generated participant-level outputs are not included.

## Article alignment

This code release is designed to accompany:

> Kang SY, Roh S, Yeo IH, Ko YK, Oh JY, Gim JA. Longitudinal Spirometric Trajectory from Normal Lung Function to PRISm and COPD in a Population-Based Korean Cohort. *International Journal of Chronic Obstructive Pulmonary Disease*. 2026;21:595625. doi:10.2147/COPD.S595625

The article analyzed the Ansan-Ansung cohort of the Korean Genome and Epidemiology Study, classified repeated spirometry across seven examinations, and used a clinically interpretable rule-based approach to define Normal-to-Normal, Normal-to-PRISm, and Normal-to-COPD trajectory groups. COPD was operationally defined using pre-bronchodilator FEV1/FVC < 0.70, and PRISm was defined as FEV1 <80% predicted with FEV1/FVC >=0.70.

## Repository structure

```text
R/
  01_prepare_spirometric_trajectories.R
  02_make_descriptive_tables_and_models.R
  03_make_figures_and_release_manifests.R
docs/
  article_alignment.md
  input_data_description.md
  output_file_description.md
  script_manifest.csv
  example_output_manifest.tsv
  manuscript_code_availability_text.txt
  repository_preflight_checklist.md
  zenodo_release_checklist.md
  zotero_zenodo_workflow.md
  zotero_bibtex_pending_doi.bib
metadata/
  spirometry_wave_variable_map.tsv
  trajectory_definitions.tsv
  baseline_covariate_candidates.tsv
data/
  README.md
example_output/
  README.md
session_info/
  README.md
release_assets/
  github_release_body_v1.0.0.md
  zenodo_metadata_v1.0.0.json
  README.md
references/
  COPD-595625.bib
README.md
LICENSE
NOTICE.md
LICENSE-ARTICLE-DERIVED-CONTENT.md
LICENSE-THIRD-PARTY-DATA.md
CITATION.cff
.zenodo.json
.gitignore
release_notes_v1.0.0.md
VERSION
repository_file_manifest.tsv
```

## Default local folder layout

```text
repository_root/
  data/
    ASAS01to10_Processed.txt.gz
  results/
    koges_prism_copd_trajectory_v1_0_0/
      1_prepare_spirometric_trajectories/
      2_descriptive_tables_and_models/
      3_figures_and_manifests/
      session_info/
```

`data/` and `results/` are ignored by Git and should not be uploaded to Zenodo unless data-provider permission explicitly allows redistribution.

## Environment variables

The workflow can be run without editing R scripts by setting environment variables.

| Variable | Purpose | Default |
|---|---|---|
| `KOGES_PROJECT_ROOT` | Repository or local project root | current working directory |
| `KOGES_DATA_DIR` | Input data directory | `<project_root>/data` |
| `KOGES_OUTPUT_DIR` | Output root | `<project_root>/results/koges_prism_copd_trajectory_v1_0_0` |
| `KOGES_RAW_FILE` | Processed KoGES phenotype/spirometry input file | `<data_dir>/ASAS01to10_Processed.txt.gz` |
| `KOGES_REQUIRE_MEDICATION_FREE` | Apply baseline medication-free filter | `TRUE` |
| `KOGES_WRITE_PRIVATE_INTERMEDIATE` | Write local private RDS for scripts 02-03 | `TRUE` |

Example in R:

```r
Sys.setenv(KOGES_PROJECT_ROOT = "/path/to/koges-prism-copd-trajectory-code_v1.0.0")
Sys.setenv(KOGES_DATA_DIR = "/path/to/secure_koges_data")
Sys.setenv(KOGES_OUTPUT_DIR = "/path/to/analysis_results/koges_prism_copd_trajectory_v1_0_0")
Sys.setenv(KOGES_RAW_FILE = "/path/to/secure_koges_data/ASAS01to10_Processed.txt.gz")
```

Do not commit local path-setting commands to GitHub.

## Script order

Run the scripts from the repository root or set `KOGES_PROJECT_ROOT` before execution.

```bash
Rscript R/01_prepare_spirometric_trajectories.R
Rscript R/02_make_descriptive_tables_and_models.R
Rscript R/03_make_figures_and_release_manifests.R
```

The first script writes a local private intermediate RDS under `results/`; scripts 02 and 03 read that file. These intermediate files may contain participant-level information and must not be committed.

## Required software

- R, tested conceptually against R 4.x workflow conventions
- R packages: `data.table`
- Optional R package: `openxlsx` for Excel workbook output in script 02

The plotting workflow uses base R graphics and does not require ggplot2.

## Data redistribution

This repository releases analysis code and documentation only. Raw KoGES participant-level data, controlled-access data, generated participant-level analysis objects, generated workbooks, and generated figures are excluded from the release package and ignored by Git.

## GitHub-Zenodo release workflow

This repository includes `.zenodo.json`, `CITATION.cff`, `release_notes_v1.0.0.md`, and `release_assets/zenodo_metadata_v1.0.0.json` so that the GitHub release can be archived directly in Zenodo.

Recommended release sequence:

1. push this repository to GitHub;
2. confirm that `data/`, `results/`, and private RDS files are absent from the GitHub tree;
3. create GitHub release tag `v1.0.0` using `release_notes_v1.0.0.md`;
4. archive the GitHub release in Zenodo;
5. obtain the Zenodo DOI;
6. import the DOI into Zotero; and
7. add the final DOI to the manuscript code availability text if needed.

