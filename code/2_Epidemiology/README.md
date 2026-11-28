# Epidemiological analyses

These scripts start from prepared, authorized study-cohort tables. UKB data acquisition, full-cohort clinical data preparation and outcome ascertainment are upstream inputs, as described in the manuscript Methods.

| Script | Analysis |
|---|---|
| `Epi_1.R` | Radiomic preprocessing, correlation pruning and covariate associations. |
| `Epi_2.R` | Clinical, protein and NMR associations; liver-fat adjustment and WHR sensitivity analysis. |
| `Epi_3.R` | Incident-disease Cox models, full-cohort LASSO selection and five-fold prediction. |
| `Revision_Epi_3_noWinsor.R` | Non-winsorized CLD prediction using the six features selected in the main analysis. |

Set `LIVER_MRI_WORKDIR` to a private absolute directory containing the following prepared inputs. All outputs also go there.

- `liver_radiomics_wat.csv`, `liver_radiomics_inp.csv`: exported row index, `ID`, then radiomic features without the `original_` prefix. Prepare by combining extraction batches, separating water/in-phase rows and retaining only identifiers and feature columns.
- `covariates.rds`: data.table with `ID`, `sex_Female`, `sex_Male`, imaging-visit `age` and `BMI`, restricted to the eligible cohort.
- `clinical_dat.rds`: data.table with `ID`, `LDL_C`, `HDL_C`, `TG`, `Lpa`, `HbA1c`, `MASLD`, `SBP`, `DBP`, `WHR`, `Smoking` (never/previous/current) and `Alcohol` (regular/occasional/rare_never), prepared using the Methods definitions and adjustments.
- `liver_dat.rds`: data.table with four columns in order: identifier, liver fat, liver iron and liver volume.
- `surv_dat.rds`: data.table with `ID` and `fu_i2_`, `prev_i2_`, `inc_i2_` columns for each of `Coronary_Artery_Disease_INTERMEDIATE`, `Diabetes_Type_2`, `Chronic_Liver_Disease_updated_v2`. Follow-up is in years from imaging; prevalence and incident-event flags are 0/1, with pre-imaging events classified as prevalent.
- For `Epi_2.R`: `protein_dat.rds` has `eid`, one metadata column, then protein values; `metabolite_dat.rds` has `eid`, `visit_index` and NMR values (the analysis selects baseline).

Requires R packages data.table, dplyr, survival, glmnet and timeROC. Run `Rscript --vanilla Epi_1.R`, then `Epi_2.R` and `Epi_3.R`; run `Revision_Epi_3_noWinsor.R` after the main prediction analysis. The sensitivity script reuses the model functions in `Epi_3.R`. The full model includes liver fat, iron and volume. LASSO selection precedes cross-validation; Cox coefficients are refitted within each training fold, matching the reported exploratory workflow.

No input data, identifiers, fitted objects or results are distributed. Keep generated files and local paths outside the code repository.
