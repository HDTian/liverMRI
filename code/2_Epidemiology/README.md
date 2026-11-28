# Epidemiological analyses

These four scripts follow the analyses in the manuscript's **Liver radiomic phenotyping** Results and **Epidemiological analysis** Methods. They start from prepared, authorized study-cohort tables; phenotype definitions and outcome ascertainment are described in Supplementary Note S2.

| Script / section | Analysis in the manuscript | Figure / table |
|---|---|---|
| `Epi_1.R`, Steps 1-3 | Contrast combination, skewness by feature class, median +/- 5 raw MAD winsorization and correlation pruning. | Fig. 2a; Fig. S1 |
| `Epi_1.R`, Step 4 | Overall and category-specific PCA; PCs explaining 80% of variance and effective dimensionality. | Fig. 2b |
| `Epi_1.R`, Steps 5-7 | Imaging-visit BMI/covariate associations; descriptive comparison of prepared cohort characteristics. | Methods; Table S6 |
| `Epi_2.R`, Step 2 | Surface area versus liver volume; water/in-phase mean-intensity contrast versus liver PDFF. | Fig. 2c-d |
| `Epi_2.R`, Steps 3 and 6 | Cardiometabolic associations and comparison of BMI versus WHR adjustment. | Fig. 2e; Fig. S2 |
| `Epi_2.R`, Steps 4-5 | Protein and NMR associations, before/after PDFF adjustment; association breadth and protein attenuation summaries. | Fig. 2f; Fig. S3 |
| `Epi_3.R`, Steps 2-3 | CAD/T2D/CLD Cox models under three adjustment sets; significant-feature counts and LASSO selection. | Fig. 2g-h; Fig. S4 |
| `Epi_3.R`, Step 4 | Fixed-panel five-fold prediction, 1/3/5-year AUROCs and paired-bootstrap differences. | Fig. 2i |
| `Revision_Epi_3_noWinsor.R` | Non-winsorized Cox associations and CLD prediction with the six features selected in the main analysis. | Fig. S5a-b |

Sections identify the corresponding panels. Outputs include the analysis tables and summaries underlying those panels; Fig. 2c-d are also saved as PDFs. PCA outputs contain eigenvalues and cumulative variance, and the incident-disease outputs contain hazard ratios, FDR-adjusted P values, sample/event counts, LASSO selections and prediction metrics.

Set `LIVER_MRI_WORKDIR` to a private absolute directory containing the following prepared inputs. All outputs also go there.

- `liver_radiomics_wat.csv`, `liver_radiomics_inp.csv`: exported row index, `ID`, then radiomic features without the `original_` prefix. Prepare by combining extraction batches, separating water/in-phase rows and retaining only identifiers and feature columns.
- `covariates.rds`: data.table with `ID`, `sex_Female`, `sex_Male`, imaging-visit `age` and `BMI`, restricted to the eligible cohort.
- `clinical_dat.rds`: data.table with `ID`, `LDL_C`, `HDL_C`, `TG`, `Lpa`, `HbA1c`, `MASLD`, `SBP`, `DBP`, `WHR`, `Smoking` (never/previous/current) and `Alcohol` (regular/occasional/rare_never), prepared using the Methods definitions and adjustments.
- `liver_dat.rds`: data.table with four columns in order: identifier, liver fat, liver iron and liver volume.
- `surv_dat.rds`: data.table with `ID` and `fu_i2_`, `prev_i2_`, `inc_i2_` columns for each of `Coronary_Artery_Disease_INTERMEDIATE`, `Diabetes_Type_2`, `Chronic_Liver_Disease_updated_v2`. Follow-up is in years from imaging; prevalence and incident-event flags are 0/1, with pre-imaging events classified as prevalent.
- For `Epi_2.R`: `protein_dat.rds` has `eid`, one metadata column, then protein values; `metabolite_dat.rds` has `eid`, `visit_index` and NMR values (the analysis selects baseline).
- For the separate descriptive section in `Epi_1.R`, optionally supply `cohort_characteristics.rds`: a prepared comparison table with `in_mri_cohort` (0/1, using the cohort definition for Table S6), numeric `*_i0` baseline and corresponding `*_i2` imaging-visit measurements. Supported baseline columns are `age_i0`, `BMI_i0`, `sex_i0` (male = 1), `SBP_i0`, `DBP_i0`, `LDL_C_i0`, `HDL_C_i0`, `TG_i0`, `Lp_a_i0`, `HbA1c_i0`, `smoking_*_i0`, `alcohol_*_i0` and `edu_years_i0`. Category indicators are 0/1. This section summarizes means/SDs or counts/percentages when the file is present.

Requires R packages data.table, dplyr, moments, survival, glmnet and timeROC. Run `Rscript --vanilla Epi_1.R`, then `Epi_2.R` and `Epi_3.R`; run `Revision_Epi_3_noWinsor.R` after the main prediction analysis. The sensitivity script reuses the model functions in `Epi_3.R`, keeping the cohort and feature panel fixed while replacing winsorized MRI measurements with their original values. The full model includes liver fat, iron and volume. LASSO selection precedes cross-validation; Cox coefficients are refitted within each training fold, matching the reported exploratory workflow.

No input data, identifiers, fitted objects or results are distributed. Keep generated files and local paths outside the code repository.
