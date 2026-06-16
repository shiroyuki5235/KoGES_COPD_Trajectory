# Input data description

## Required local input

The default input expected by script 01 is:

```text
data/ASAS01to10_Processed.txt.gz
```

This is a local processed KoGES phenotype/spirometry file and is not included in this repository.

## Required identifier

The input file must contain:

- `DIST_ID`: participant identifier used only locally for merging repeated measurements.

`DIST_ID` and all participant-level files are excluded from GitHub and Zenodo releases.

## Required spirometry variables

The public script expects the following variables by default:

| Wave | FEV1 % predicted | FEV1/FVC ratio |
|---|---|---|
| AS01 | `AS01_SPFEVPP` | `AS01_SPFEV_FVCP` |
| AS02 | `AS02_SPFEVPP` | `AS02_SPFEV_FVCP` |
| AS03 | `AS03_SPFEVPP` | `AS03_SPFEV_FVCP` |
| AS04 | `AS04_SP1_3` | `AS04_SP3_1` |
| AS05 | `AS05_SP1_3` | `AS05_SP3_1` |
| AS06 | `AS06_SP1_3` | `AS06_SP3_1` |
| AS07 | `AS07_SP1_3` | `AS07_SP3_1` |

Fallback FEV1 % predicted columns `AS04_SP2_3`-`AS07_SP2_3` are retained in the script for local dictionary differences.

## Medication-free restriction

By default, the public script applies a baseline medication-free restriction using `AS01_DRUG`. Values `0` or `1` are treated as no baseline medication history. This assumption should be confirmed against the local KoGES variable dictionary before formal reruns.

Set `KOGES_REQUIRE_MEDICATION_FREE=FALSE` to disable this restriction.
