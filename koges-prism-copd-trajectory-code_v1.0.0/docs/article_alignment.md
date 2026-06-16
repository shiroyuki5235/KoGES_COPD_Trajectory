# Article alignment

This repository is aligned with the article:

Kang SY, Roh S, Yeo IH, Ko YK, Oh JY, Gim JA. Longitudinal Spirometric Trajectory from Normal Lung Function to PRISm and COPD in a Population-Based Korean Cohort. *International Journal of Chronic Obstructive Pulmonary Disease*. 2026;21:595625. doi:10.2147/COPD.S595625

## Analysis concept

The article evaluated long-term spirometric trajectories from normal baseline spirometry to PRISm or COPD in the KoGES Ansan-Ansung cohort across seven examinations over approximately 12 years.

## Spirometric definitions

- Normal: FEV1 >=80% predicted and FEV1/FVC >=0.70.
- PRISm: FEV1 <80% predicted and FEV1/FVC >=0.70.
- COPD: FEV1/FVC <0.70.

Because repeated post-bronchodilator measurements were not available, COPD is operationally defined using pre-bronchodilator spirometry.

## Rule-based trajectory definitions

The public workflow implements the same transparent rule-based trajectory logic described in the article:

- NN: baseline normal and all seven examinations normal.
- NP: baseline normal, first PRISm after baseline, final PRISm, and sustained PRISm after first PRISm without COPD.
- NC: baseline normal, first COPD after baseline, final COPD, and sustained COPD after first COPD; PRISm before COPD is allowed.

Non-monotone or non-target patterns are excluded from the final target-trajectory cohort.

## Manuscript output targets

The scripts generate local source files corresponding to:

- Figure 1: participant-selection flow source counts.
- Table 1: distribution of spirometric trajectory groups.
- Table 2: longitudinal summary across seven examinations.
- Figure 2: individual-level longitudinal trajectories of FEV1 (% predicted) and FEV1/FVC.
- Figure 3: population distribution of FEV1 (% predicted) and FEV1/FVC across examinations.
- Table 3: baseline characteristics across trajectory groups.
- Table 4: multivariable logistic regression for COPD trajectory progression.

Generated outputs are not included in the public repository.
