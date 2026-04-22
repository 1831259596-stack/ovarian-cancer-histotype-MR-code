# IJMS code bundle (flattened, all files in one folder)

This folder contains the reordered and renamed code files for the IJMS ovarian-cancer MR manuscript.
All files have been flattened into a single directory so they can be uploaded to one GitHub repository root.

## Recommended run order

### Result 1–2: metabolome-wide screening, pathway enrichment, pathway-tracing UVMR, BWMR
1. `01_config_result1_result2.R`
2. `02_utils_result1_result2.R`
3. `03_result1_metabolomewide_mr_screening.R`
4. `04_result1_pathway_enrichment_and_plots.R`
5. `05_result2_univariable_pathway_mr.R`
6. `06_result2_bwmr_validation.R`
7. `07_result2_build_master_tables.R`
8. `08_result2_plot_overview_heatmap.R`
9. `09_result2_plot_panel_forestplots.R`
10. `10_run_result1_result2_pipeline.R` (optional wrapper)

### Result 3: pathway-restricted MVMR
11. `11_result3_generic_online_mvmr_template.R`

### Result 4: drug-target MR, colocalization, triangulation, mediation
12. `12_config_drug_target.R`
13. `13_utils_drug_target_common.R`
14. `14_prepare_target_instruments.R`
15. `15_drug_target_primary_MR.R`
16. `16_drug_target_sensitivity_MR.R`
17. `17_target_metabolite_screening.R`
18. `18_target_metabolite_outcome_triangulation.R`
19. `19_colocalization_workflow.R`
20. `20_plotting_drug_target_chapter.R`
21. `21_two_step_mediation.R`
22. `22_mediator_mvmr_robustness.R`
23. `23_export_supp_table11_bundle.R`
24. `24_export_reproducibility_bundle.R`

## Important note
- `11_result3_generic_online_mvmr_template.R` is still a reusable generic template rather than a fully manuscript-specific Result 3 production pipeline.
- If you want a fully publication-ready Result 3 bundle, you should later split it into config / model-running / table-export / plotting scripts.

## Suggested GitHub root files
- `README.md`
- `LICENSE`
- `CITATION.cff`
- `.gitignore`
- `GITHUB_UPLOAD_GUIDE.md`
- `GITHUB_REQUIRED_FILES_CHECKLIST.md`

For script-to-manuscript mapping, see `25_SCRIPT_STEP_MAPPING.md`.
