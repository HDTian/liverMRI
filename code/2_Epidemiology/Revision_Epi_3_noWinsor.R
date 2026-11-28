# =============================================================================
# Author: Haodong Tian
# Description: Repeat incident-disease Cox associations and fixed-panel CLD
#              prediction without winsorization (Supplementary Fig. S5),
#              retaining the main cohort and feature panel.
# Inputs: Main merged.rds, original contrast-specific radiomics CSVs, prepared
#         clinical/follow-up inputs and sec2_lasso_selected_new.rds.
# Outputs: Cox results/counts and fixed-six-feature CLD predictions/metrics under
#          Revision_Epi_3_noWinsor/ in the private working directory.
# Note: Comments and sensitive paths have been cleaned for journal code review.
# =============================================================================

## Pipeline overview:
## Step 0: Import the shared functions and set local directories.
## Step 1: Read the original, un-winsorized radiomic features.
## Step 2: Replace feature values while keeping the cohort and feature panel fixed.
## Step 3: Repeat minimal, augmented and full Cox models (Fig. S5a).
## Step 4: Repeat CLD prediction using the main six-feature selection (Fig. S5b).


### Step 0: Shared functions and directories ----------------------------------
script_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_dir <- dirname(normalizePath(sub("^--file=", "", script_arg[1])))
# Import functions only; the main analysis in Epi_3.R is guarded.
source(file.path(script_dir, "Epi_3.R"))
library(dplyr)

work_dir <- normalizePath(required_path("LIVER_MRI_WORKDIR"), mustWork = TRUE)
epi_dir <- work_dir
noWinsor_output_dir <- file.path(work_dir, "Revision_Epi_3_noWinsor")
dir.create(noWinsor_output_dir, recursive = TRUE, showWarnings = FALSE)


### Step 1: Read the original radiomic features -------------------------------
merged_winsor <- readRDS(file.path(epi_dir, "merged.rds"))
wat_liver_raw <- read.csv(file.path(epi_dir, "liver_radiomics_wat.csv"))
inp_liver_raw <- read.csv(file.path(epi_dir, "liver_radiomics_inp.csv"))
wat_liver_raw <- wat_liver_raw[, -1]
inp_liver_raw <- inp_liver_raw[, -1]
id_col <- "ID"
stopifnot(id_col %in% names(wat_liver_raw), id_col %in% names(inp_liver_raw))
# Match the water/in-phase feature naming used in Epi_1.R.
inp_liver_raw2 <- inp_liver_raw %>% select(-starts_with("shape_")) %>% rename_with(~ paste0(.x, "_inp"), -all_of(id_col))
all_liver_raw <- wat_liver_raw %>% left_join(inp_liver_raw2, by = id_col)
all_liver_raw <- na.omit(all_liver_raw)

### Step 2: Keep the cohort and feature panel fixed ---------------------------
non_mri_cols <- c("ID", "sex_Female", "sex_Male", "age", "BMI", "age_c", "age2_c")
fixed_mri_features <- setdiff(names(merged_winsor), non_mri_cols)
stopifnot(length(fixed_mri_features) == 84L, all(fixed_mri_features %in% names(all_liver_raw)), anyDuplicated(as.character(all_liver_raw$ID)) ==
  0L, anyDuplicated(as.character(merged_winsor$ID)) == 0L)
# Match by ID before replacing values; do not repeat feature pruning.
raw_index <- match(as.character(merged_winsor$ID), as.character(all_liver_raw$ID))
stopifnot(!anyNA(raw_index))
merged <- copy(as.data.table(merged_winsor))
for (feature_name in fixed_mri_features) {
  set(merged, j = feature_name, value = all_liver_raw[[feature_name]][raw_index])
}
stopifnot(nrow(merged) == nrow(merged_winsor), identical(names(merged), names(merged_winsor)), !anyNA(merged[,
  ..fixed_mri_features]))


### Step 3: Non-winsorized incident-disease associations (Fig. S5a) ------------
with(prepare_incident_data(merged, work_dir), {
  # Use the same endpoints, covariates and per-SD scaling as the main Cox analysis.
  res_minimal <- list()
  res_augmented <- list()
  res_full <- list()
  for (d in diseases) {
    res_minimal[[d]] <- run_single_cox(DT, d, clin_minimal, feat_names)
    res_minimal[[d]][, p_FDR := p.adjust(p, method = "BH")]
    res_augmented[[d]] <- run_single_cox(DT, d, clin_augmented[[d]], feat_names)
    res_augmented[[d]][, p_FDR := p.adjust(p, method = "BH")]
    res_full[[d]] <- run_single_cox(DT, d, clin_full[[d]], feat_names)
    res_full[[d]][, p_FDR := p.adjust(p, method = "BH")]
  }
  all_res <- rbindlist(lapply(seq_along(diseases), function(i) {
    d <- diseases[i]
    lab <- disease_labels[i]
    rbind(
      res_minimal[[d]][, .(Disease = lab, Model = "Minimal", Feature, N, N_event, HR, LCL, UCL, p, p_FDR)],
      res_augmented[[d]][, .(Disease = lab, Model = "Augmented", Feature, N, N_event, HR, LCL, UCL, p, p_FDR)],
      res_full[[d]][, .(Disease = lab, Model = "Full", Feature, N, N_event, HR, LCL, UCL, p, p_FDR)]
    )
  }))
  bar_dat <- all_res[, .(N_sig = sum(p_FDR < 0.05, na.rm = TRUE)), by = .(Disease, Model)]
  saveRDS(all_res, file.path(noWinsor_output_dir, "sec1_coxph_all_noWinsor.rds"))
  saveRDS(bar_dat, file.path(noWinsor_output_dir, "sec1_coxph_signal_counts_noWinsor.rds"))


  ### Step 4: Fixed-six-feature CLD prediction (Fig. S5b) -----------------------
  d <- "Chronic_Liver_Disease_updated_v2"
  # Reuse the main analysis selection; LASSO is not rerun for this comparison.
  fixed_lasso <- as.data.table(readRDS(file.path(epi_dir, "sec2_lasso_selected_new.rds")))
  fixed6 <- unique(fixed_lasso[Disease == "CLD" & !is.na(Feature), Feature])
  stopifnot(length(fixed6) == 6, all(fixed6 %in% names(DT_lasso)))
  full_cov <- clin_num[[d]]
  cld_models <- list(A = setdiff(full_cov, c("liver_fat", "liver_iron", "liver_volume")), B = full_cov, C = c(full_cov,
    fixed6))
  # Use the same covariates, five-fold procedure and seed as in the main analysis.
  cld_pool <- run_prediction(DT_lasso, d, cld_models, n_fold = 5, seed = 1123)
  cld_results <- rbindlist(lapply(names(cld_models), function(m) {
    x <- calc_metrics(cld_pool[[m]], t_horizon = c(1, 3, 5))
    x[, `:=`(Disease = "CLD", Scenario = m, Model = c(A = "Augmented", B = "+ liver fat/iron/volume", C = "+ liver fat/iron/volume + fixed six MRI features")[m])]
    x
  }))

  # Keep individual predictions and summary tables in the private output directory.
  saveRDS(cld_pool, file.path(noWinsor_output_dir, "CLD_fixed6_prediction_pool_noWinsor.rds"))
  saveRDS(cld_results, file.path(noWinsor_output_dir, "CLD_fixed6_prediction_results_noWinsor.rds"))
  fwrite(cld_results, file.path(noWinsor_output_dir, "CLD_fixed6_prediction_results_noWinsor.csv"))
})
