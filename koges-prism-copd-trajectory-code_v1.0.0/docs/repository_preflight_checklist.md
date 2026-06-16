# Repository preflight checklist

Before pushing to GitHub or archiving in Zenodo, confirm the following.

## Required checks

- [ ] `data/` contains only `README.md` in the Git-tracked tree.
- [ ] `results/` is absent from the Git-tracked tree.
- [ ] No `*.rds`, `*.RData`, `*.xlsx`, raw KoGES files, PLINK files, or participant-level tables are tracked.
- [ ] No local paths such as drive letters, home folders, institution network paths, or cloud-sync folders are present.
- [ ] `.zenodo.json` is valid JSON.
- [ ] `CITATION.cff` has no private email unless intentionally included.
- [ ] `release_notes_v1.0.0.md` matches the GitHub tag.
- [ ] `repository_file_manifest.tsv` has been regenerated after final edits.

## Suggested command-line checks

```bash
grep -RInE "([A-Za-z]:/|/Users/|/home/|private_network|personal_email_marker)" . --exclude-dir=.git
find . -type f \( -name "*.rds" -o -name "*.RData" -o -name "*.xlsx" -o -name "ASAS01to10*" \)
```

The first command should return no matches unless the string appears in this checklist as an example.
