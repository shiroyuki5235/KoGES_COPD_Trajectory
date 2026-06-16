# Output file description

Outputs are generated locally under:

```text
results/koges_prism_copd_trajectory_v1_0_0/
```

The `results/` folder is ignored by Git.

## Script 01 outputs

```text
1_prepare_spirometric_trajectories/
  aggregate/
    run_parameters_redacted.tsv
    spirometry_wave_variable_map.tsv
    baseline_covariate_column_map.tsv
    figure1_flow_counts_source.tsv
    table1_distribution_of_spirometric_trajectory_groups.tsv
    table2_longitudinal_summary_across_seven_examinations.tsv
    class_counts_by_examination.tsv
    analysis_notes.txt
  private/
    trajectory_analysis_data_private.rds
trajectory_analysis_data_private.rds
```

The RDS files may contain participant-level rows and should not be released.

## Script 02 outputs

```text
2_descriptive_tables_and_models/
  table3_baseline_characteristics_by_trajectory.tsv
  table4_multivariable_logistic_regression_NC_vs_NN.tsv
  trajectory_group_distribution_reexport.tsv
  KoGES_PRISm_COPD_trajectory_tables_v1_0_0.xlsx      # only if openxlsx is installed
```

## Script 03 outputs

```text
3_figures_and_manifests/
  figure1_flow_counts_source.tsv
  figure2_trajectory_source_redacted_ids.tsv
  figure3_population_distribution_source.tsv
  generated_output_manifest.tsv
  figures/
    Figure2_individual_longitudinal_trajectories.pdf
    Figure2_individual_longitudinal_trajectories_1200dpi.png
    Figure3_population_distribution_across_examinations.pdf
    Figure3_population_distribution_across_examinations_1200dpi.png
```

Figure source files should be reviewed before sharing because they may encode individual trajectories even with redacted IDs.
