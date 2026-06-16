# Zenodo release checklist

This repository includes `.zenodo.json` and `CITATION.cff` for immediate GitHub-Zenodo archiving.

## One-time Zenodo setup

1. Log in to Zenodo.
2. Connect the GitHub account or organization that will host this repository.
3. Enable archiving for this repository.

## Release steps

1. Push the final repository to GitHub.
2. Confirm that only code, metadata, and documentation are tracked.
3. Create GitHub release `v1.0.0`.
4. Use the text from `release_notes_v1.0.0.md` as the release body.
5. Wait for Zenodo to archive the release.
6. Copy the Zenodo DOI.
7. Update the manuscript code availability text if needed.
8. Import the Zenodo DOI into Zotero.

## Files that should be present before release

- `README.md`
- `LICENSE`
- `NOTICE.md`
- `CITATION.cff`
- `.zenodo.json`
- `release_notes_v1.0.0.md`
- `repository_file_manifest.tsv`
- `R/01_prepare_spirometric_trajectories.R`
- `R/02_make_descriptive_tables_and_models.R`
- `R/03_make_figures_and_release_manifests.R`

## Files that should not be present in GitHub/Zenodo release

- raw KoGES data
- `ASAS01to10_Processed.txt.gz`
- generated participant-level RDS files
- generated Excel workbooks containing local analysis outputs
- local `results/` folder
- local path configuration files
