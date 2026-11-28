# =============================================================================
# Author: Haodong Tian
# Description: Fit incident-disease Cox models, select MRI features with
#              LASSO, and evaluate five-fold prediction for CAD, T2D and
#              CLD (Fig. 2g-i; Incident disease analysis Methods).
# Inputs: merged.rds, clinical_dat.rds, liver_dat.rds and surv_dat.rds in LIVER_MRI_WORKDIR.
# Outputs: Single-feature Cox results, selected MRI features, pooled predictions, prediction
#          metrics and AUROC differences.
# Note: Comments and sensitive paths have been cleaned for journal code review.
# =============================================================================

## Pipeline overview:
## Step 0: Load packages and define the shared model functions.
## Step 1: Prepare follow-up, standardized features and covariates.
## Step 2: Fit minimal, augmented and full Cox models (Fig. 2g; Fig. S4).
## Step 3: Select MRI features with full-cohort LASSO (Fig. 2h).
## Step 4: Evaluate fixed-panel prediction and paired AUROC differences (Fig. 2i).


### Step 0: Packages and shared model functions -------------------------------
library(data.table)
library(survival)
library(glmnet)
library(timeROC)


# Read the local work-directory setting without embedding a private path.
required_path <- function(name) {
  value <- Sys.getenv(name, unset = "")
  if (!nzchar(value))
    stop("Set ", name, " to your authorized input/work path.")
  path.expand(value)
}


## Single-feature Cox models --------------------------------------------------
run_single_cox <- function(dt, d, clin_terms, feat_names) {
  fu_col <- paste0("fu_i2_", d)
  inc_col <- paste0("inc_i2_", d)
  prev_col <- paste0("prev_i2_", d)
  # Exclude disease prevalent at imaging; retain positive follow-up below.
  dt_inc <- dt[get(prev_col) == 0]
  dt_inc[, time := get(fu_col)]
  dt_inc[, event := get(inc_col)]
  dt_inc <- dt_inc[!is.na(time) & time > 0]
  cat(sprintf("  Disease: %s | at-risk: %d | events: %d\n", d, nrow(dt_inc), sum(dt_inc$event)))
  rbindlist(lapply(feat_names, function(feat) {
    form <- as.formula(paste("Surv(time, event) ~", paste(c(clin_terms, feat), collapse = " + ")))
    fit <- tryCatch(coxph(form, data = dt_inc), error = function(e) NULL)
    if (is.null(fit))
      return(NULL)
    co <- summary(fit)$coefficients
    if (!(feat %in% rownames(co)))
      return(NULL)
    est <- co[feat, "coef"]
    se <- co[feat, "se(coef)"]
    p <- co[feat, "Pr(>|z|)"]
    data.table(Feature = feat, HR = exp(est), LCL = exp(est - 1.96 * se), UCL = exp(est + 1.96 * se), p = p,
      N = fit$n, N_event = fit$nevent)
  }))
}

## LASSO feature selection ----------------------------------------------------
run_lasso <- function(dt, d, clin_vars, mri_vars) {
  fu_col <- paste0("fu_i2_", d)
  inc_col <- paste0("inc_i2_", d)
  prev_col <- paste0("prev_i2_", d)
  dt_inc <- dt[get(prev_col) == 0]
  dt_inc[, time := get(fu_col)]
  dt_inc[, event := get(inc_col)]
  dt_inc <- dt_inc[!is.na(time) & time > 0]
  all_vars <- c(clin_vars, mri_vars)
  dt_clean <- na.omit(dt_inc[, c("time", "event", all_vars), with = FALSE])
  cat(sprintf("  %s | N=%d | events=%d\n", d, nrow(dt_clean), sum(dt_clean$event)))
  X <- as.matrix(dt_clean[, ..all_vars])
  Y <- Surv(dt_clean$time, dt_clean$event)
  # Penalize MRI coefficients only; retain all specified clinical covariates.
  p_fac <- ifelse(all_vars %in% mri_vars, 1, 0)
  set.seed(1123)
  # Select lambda using ten-fold CV within the full analytic cohort.
  cv_fit <- cv.glmnet(X, Y, family = "cox", alpha = 1, penalty.factor = p_fac, nfolds = 10, standardize = FALSE)
  coefs <- coef(cv_fit, s = "lambda.min")
  res <- data.table(Feature = rownames(coefs), Coef = as.numeric(coefs))
  selected <- res[Coef != 0 & Feature %in% mri_vars][order(-abs(Coef))]
  cat(sprintf("  Selected %d MRI features (lambda.min)\n", nrow(selected)))
  print(selected)
  return(list(cv_fit = cv_fit, selected = selected, N = nrow(dt_clean), N_event = sum(dt_clean$event)))
}

## Five-fold prediction -------------------------------------------------------
run_prediction <- function(dt, d, model_list, n_fold = 5, seed = 1123) {
  fu_col <- paste0("fu_i2_", d)
  inc_col <- paste0("inc_i2_", d)
  prev_col <- paste0("prev_i2_", d)
  dt_inc <- dt[get(prev_col) == 0]
  dt_inc[, time := get(fu_col)]
  dt_inc[, event := get(inc_col)]
  dt_inc <- dt_inc[!is.na(time) & time > 0]
  # Use the same complete-case cohort and fold allocation for all model comparisons.
  all_vars <- unique(unlist(model_list))
  dt_clean <- na.omit(dt_inc[, c("time", "event", all_vars), with = FALSE])
  cat(sprintf("  %s | N=%d | events=%d\n", d, nrow(dt_clean), sum(dt_clean$event)))
  set.seed(seed)
  folds <- sample(rep(1:n_fold, length.out = nrow(dt_clean)))
  pool <- list()
  for (m_lab in names(model_list)) {
    v <- model_list[[m_lab]]
    pool_res <- rbindlist(lapply(1:n_fold, function(k) {
      train <- dt_clean[folds != k]
      test <- dt_clean[folds == k]
      cols <- c("time", "event", v)
      # Re-estimate coefficients in the training fold, then predict the held-out fold.
      fit <- coxph(Surv(time, event) ~ ., data = train[, ..cols])
      risk <- as.numeric(predict(fit, newdata = test[, ..v], type = "lp"))
      data.table(time = test$time, event = test$event, risk = risk)
    }))
    pool[[m_lab]] <- pool_res
  }
  return(pool)
}

## Prediction metrics and uncertainty ----------------------------------------
calc_metrics <- function(pool_res, t_horizon = c(1, 3, 5)) {
  surv_obj <- Surv(pool_res$time, pool_res$event)
  c_obj <- concordance(surv_obj ~ pool_res$risk)
  C <- c_obj$concordance
  if (C < 0.5)
    C <- 1 - C
  C_se <- sqrt(c_obj$var)
  auc_obj <- timeROC(T = pool_res$time, delta = pool_res$event, marker = pool_res$risk, cause = 1, weighting = "marginal",
    times = t_horizon)
  auc <- auc_obj$AUC
  set.seed(1123)
  # Bootstrap the pooled held-out predictions to obtain time-dependent AUROC intervals.
  auc_boots <- replicate(1000, {
    idx <- sample(nrow(pool_res), replace = TRUE)
    d <- pool_res[idx]
    timeROC(T = d$time, delta = d$event, marker = d$risk, cause = 1, weighting = "marginal", times = t_horizon)$AUC
  })
  auc_ci <- t(apply(auc_boots, 1, quantile, probs = c(0.025, 0.975), na.rm = TRUE))
  data.table(C_index = C, C_se = C_se, AUROC_1yr = auc[1], AUROC_1yr_lo = auc_ci[1, 1], AUROC_1yr_hi = auc_ci[1,
    2], AUROC_3yr = auc[2], AUROC_3yr_lo = auc_ci[2, 1], AUROC_3yr_hi = auc_ci[2, 2], AUROC_5yr = auc[3], AUROC_5yr_lo = auc_ci[3,
    1], AUROC_5yr_hi = auc_ci[3, 2])
}

# Paired bootstrap: resample the same individuals in both prediction models.
get_delta_auroc <- function(pool1, pool2, t_horizon = c(1, 3, 5), n_boot = 1000) {
  set.seed(1123)
  deltas <- replicate(n_boot, {
    idx <- sample(nrow(pool1), replace = TRUE)
    a1 <- timeROC(T = pool1$time[idx], delta = pool1$event[idx], marker = pool1$risk[idx], cause = 1, weighting = "marginal",
      times = t_horizon)$AUC
    a2 <- timeROC(T = pool2$time[idx], delta = pool2$event[idx], marker = pool2$risk[idx], cause = 1, weighting = "marginal",
      times = t_horizon)$AUC
    a2 - a1
  })
  q <- t(apply(deltas, 1, quantile, probs = c(0.025, 0.975), na.rm = TRUE))
  med <- apply(deltas, 1, median, na.rm = TRUE)
  cat(sprintf("  Delta AUROC 1yr: %.4f (%.4f, %.4f) %s\n", med[1], q[1, 1], q[1, 2], ifelse(q[1, 1] > 0, "*sig*",
    "")))
  cat(sprintf("  Delta AUROC 3yr: %.4f (%.4f, %.4f) %s\n", med[2], q[2, 1], q[2, 2], ifelse(q[2, 1] > 0, "*sig*",
    "")))
  cat(sprintf("  Delta AUROC 5yr: %.4f (%.4f, %.4f) %s\n", med[3], q[3, 1], q[3, 2], ifelse(q[3, 1] > 0, "*sig*",
    "")))
  return(data.table(Horizon = c("1yr", "3yr", "5yr"), Delta_AUROC = med, AUROC_lo = q[, 1], AUROC_hi = q[, 2]))
}


### Step 1: Prepare the model inputs ------------------------------------------
prepare_incident_data <- function(merged, work_dir) {
  DT <- copy(as.data.table(merged))
  surv_dat <- as.data.table(readRDS(file.path(work_dir, "surv_dat.rds")))
  if ("sex_Male" %in% names(DT))
    DT[, sex_Male := NULL]
  if (!("age_c" %in% names(DT)))
    DT[, age_c := age - mean(age, na.rm = TRUE)]
  if (!("age2_c" %in% names(DT)))
    DT[, age2_c := age_c^2]
  feat_names <- setdiff(names(DT), c("ID", "sex_Female", "sex_Male", "age", "BMI", "age_c", "age2_c"))
  DT <- merge(DT, surv_dat[, .SD, .SDcols = c("ID", grep("fu_i2_|prev_i2_|inc_i2_", names(surv_dat), value = TRUE))],
    by = "ID")
  clinical_dat <- as.data.table(readRDS(file.path(work_dir, "clinical_dat.rds")))
  DT <- merge(DT, clinical_dat, by = "ID", all.x = TRUE)
  liver_dat <- as.data.table(readRDS(file.path(work_dir, "liver_dat.rds")))
  names(liver_dat) <- c("ID", "liver_fat", "liver_iron", "liver_volume")
  DT <- merge(DT, liver_dat[, .(ID, liver_fat, liver_iron, liver_volume)], by = "ID", all.x = TRUE)
  # Standardize MRI features for the reported per-SD analyses.
  DT[, (feat_names) := lapply(.SD, function(x) as.numeric(scale(x))), .SDcols = feat_names]
  diseases <- c("Coronary_Artery_Disease_INTERMEDIATE", "Diabetes_Type_2", "Chronic_Liver_Disease_updated_v2")
  disease_labels <- c("CAD", "T2D", "CLD")
  clin_minimal <- c("age_c", "age2_c", "sex_Female", "age_c:sex_Female", "age2_c:sex_Female", "BMI")
  clin_augmented <- list(Coronary_Artery_Disease_INTERMEDIATE = c(clin_minimal, "LDL_C", "HDL_C", "TG", "HbA1c",
    "Smoking", "SBP"), Diabetes_Type_2 = c(clin_minimal, "HbA1c", "TG", "WHR", "Smoking"), Chronic_Liver_Disease_updated_v2 = c(clin_minimal,
    "Alcohol", "TG", "Smoking"))
  # The full model adds liver fat, liver iron and liver volume.
  clin_full <- lapply(clin_augmented, function(x) c(x, "liver_fat", "liver_iron", "liver_volume"))

  # Encode categorical covariates and interactions for the glmnet design matrix.
  DT_lasso <- copy(DT)
  DT_lasso[, Smoking_previous := as.integer(Smoking == "previous")]
  DT_lasso[, Smoking_current := as.integer(Smoking == "current")]
  DT_lasso[, Alcohol_occasional := as.integer(Alcohol == "occasional")]
  DT_lasso[, Alcohol_rare_never := as.integer(Alcohol == "rare_never")]
  DT_lasso[, age_sex := age_c * sex_Female]
  DT_lasso[, age2_sex := age2_c * sex_Female]
  base_num <- c("age_c", "age2_c", "sex_Female", "BMI", "age_sex", "age2_sex")
  clin_num <- list(Coronary_Artery_Disease_INTERMEDIATE = c(base_num, "LDL_C", "HDL_C", "TG", "HbA1c", "Smoking_previous",
    "Smoking_current", "SBP", "liver_fat", "liver_iron", "liver_volume"), Diabetes_Type_2 = c(base_num, "HbA1c",
    "TG", "WHR", "Smoking_previous", "Smoking_current", "liver_fat", "liver_iron", "liver_volume"), Chronic_Liver_Disease_updated_v2 = c(base_num,
    "Alcohol_occasional", "Alcohol_rare_never", "TG", "Smoking_previous", "Smoking_current", "liver_fat", "liver_iron",
    "liver_volume"))
  list(DT = DT, DT_lasso = DT_lasso, feat_names = feat_names, diseases = diseases, disease_labels = disease_labels,
    clin_minimal = clin_minimal, clin_augmented = clin_augmented, clin_full = clin_full, clin_num = clin_num)
}


### Run the main analysis -----------------------------------------------------

# This guard lets the sensitivity script source the functions without rerunning the main analysis.
if (sys.nframe() == 0L) {
  work_dir <- normalizePath(required_path("LIVER_MRI_WORKDIR"), mustWork = TRUE)
  merged <- readRDS(file.path(work_dir, "merged.rds"))
  with(prepare_incident_data(merged, work_dir), {
    ## Step 2: Single-feature Cox associations (Fig. 2g; Fig. S4) -----------------
    res_minimal <- list()
    res_augmented <- list()
    res_full <- list()
    for (i in seq_along(diseases)) {
      d <- diseases[i]
      lab <- disease_labels[i]
      cat(sprintf("\n===== %s (minimal) =====\n", lab))
      res_minimal[[d]] <- run_single_cox(DT, d, clin_minimal, feat_names)
      res_minimal[[d]][, p_FDR := p.adjust(p, method = "BH")]
      cat(sprintf("  FDR<0.05: %d / %d\n", sum(res_minimal[[d]]$p_FDR < 0.05), nrow(res_minimal[[d]])))
      cat(sprintf("\n===== %s (augmented) =====\n", lab))
      res_augmented[[d]] <- run_single_cox(DT, d, clin_augmented[[d]], feat_names)
      res_augmented[[d]][, p_FDR := p.adjust(p, method = "BH")]
      cat(sprintf("  FDR<0.05: %d / %d\n", sum(res_augmented[[d]]$p_FDR < 0.05), nrow(res_augmented[[d]])))
      cat(sprintf("\n===== %s (augmented + liver fat/iron/volume) =====\n", lab))
      res_full[[d]] <- run_single_cox(DT, d, clin_full[[d]], feat_names)
      res_full[[d]][, p_FDR := p.adjust(p, method = "BH")]
      cat(sprintf("  FDR<0.05: %d / %d\n", sum(res_full[[d]]$p_FDR < 0.05), nrow(res_full[[d]])))
    }
    saveRDS(res_minimal, file = file.path(work_dir, "sec1_coxph_res_minimal.rds"))
    saveRDS(res_augmented, file = file.path(work_dir, "sec1_coxph_res_augmented.rds"))
    saveRDS(res_full, file = file.path(work_dir, "sec1_coxph_res_full.rds"))
    all_res <- rbindlist(lapply(seq_along(diseases), function(i) {
      d <- diseases[i]
      lab <- disease_labels[i]
      rbind(res_minimal[[d]][, .(Disease = lab, Model = "Minimal", Feature, N, N_event, HR, LCL, UCL, p, p_FDR)],
        res_augmented[[d]][, .(Disease = lab, Model = "Augmented", Feature, N, N_event, HR, LCL, UCL, p, p_FDR)],
        res_full[[d]][, .(Disease = lab, Model = "Full", Feature, N, N_event, HR, LCL, UCL, p, p_FDR)])
    }))
    saveRDS(all_res, file = file.path(work_dir, "sec1_coxph_all.rds"))

    # Fig. 2g: count significant radiomic features within each endpoint/model.
    bar_dat <- all_res[, .(N_sig = sum(p_FDR < 0.05, na.rm = TRUE)), by = .(Disease, Model)]
    saveRDS(bar_dat, file.path(work_dir, "sec1_coxph_signal_counts.rds"))

    ## Step 3: Full-cohort LASSO selection (Fig. 2h) -------------------------------
    # Keep the selected MRI features fixed for the subsequent prediction folds.
    lasso_res <- list()
    for (i in seq_along(diseases)) {
      d <- diseases[i]
      lab <- disease_labels[i]
      cat(sprintf("\n===== LASSO: %s =====\n", lab))
      lasso_res[[d]] <- run_lasso(DT_lasso, d, clin_num[[d]], feat_names)
    }
    saveRDS(lasso_res, file = file.path(work_dir, "sec2_lasso_res_new.rds"))
    lasso_selected <- rbindlist(lapply(seq_along(diseases), function(i) {
      d <- diseases[i]
      lab <- disease_labels[i]
      sel <- lasso_res[[d]]$selected
      if (nrow(sel) == 0)
        return(data.table(Disease = lab, Feature = NA_character_, Coef = NA_real_))
      sel[, Disease := lab]
      sel
    }), use.names = TRUE)
    saveRDS(lasso_selected, file = file.path(work_dir, "sec2_lasso_selected_new.rds"))
    print(lasso_selected)

    # Fig. 2h: link the CLD augmented/full Cox estimates to LASSO-selected features.
    cld_volcano <- copy(all_res[Disease == "CLD" & Model %in% c("Augmented", "Full")])
    cld_volcano[, logHR := log(HR)]
    cld_volcano[, negLog10FDR := -log10(p_FDR)]
    cld_volcano[, LASSO_selected := Feature %in% lasso_selected[Disease == "CLD" & !is.na(Feature), Feature]]
    saveRDS(cld_volcano, file.path(work_dir, "sec2_CLD_Cox_LASSO.rds"))

    ## Step 4: Prediction and incremental AUROC (Fig. 2i) --------------------------
    # A: clinical covariates; B: A + liver fat/iron/volume; C: B + selected MRI features.
    pred_models <- lapply(seq_along(diseases), function(i) {
      d <- diseases[i]
      lab <- disease_labels[i]
      sel_mri <- lasso_selected[Disease == lab & !is.na(Feature), Feature]
      aug_no_fi <- setdiff(clin_num[[d]], c("liver_fat", "liver_iron", "liver_volume"))
      list(A = aug_no_fi, B = clin_num[[d]], C = c(clin_num[[d]], sel_mri))
    })
    names(pred_models) <- disease_labels

    # Pool held-out predictions and summarize the discrimination metrics.
    # Selection used the full cohort, so these exploratory estimates are conditional
    # on that fixed panel and may overestimate performance, as noted in the Methods.
    pred_pool <- list()
    pred_summary <- list()
    for (i in seq_along(diseases)) {
      d <- diseases[i]
      lab <- disease_labels[i]
      cat(sprintf("\n===== Prediction: %s =====\n", lab))
      pred_pool[[lab]] <- run_prediction(DT_lasso, d, pred_models[[lab]])
      pred_summary[[lab]] <- rbindlist(lapply(names(pred_models[[lab]]), function(m) {
        cat(sprintf("  Computing metrics for %s-%s...\n", lab, m))
        res <- calc_metrics(pred_pool[[lab]][[m]])
        res[, `:=`(Disease = lab, Scenario = m)]
      }))
    }
    saveRDS(pred_pool, file = file.path(work_dir, "sec3_pred_pool_new.rds"))
    final_pred <- rbindlist(pred_summary)
    final_pred[, Scenario_label := c(A = "Augmented", B = "+ Liver fat/iron/volume", C = "+ Liver fat/iron/volume + LASSO MRIs")[Scenario]]
    final_pred[, C_index_fmt := sprintf("%.3f (%.3f, %.3f)", C_index, C_index - 1.96 * C_se, C_index + 1.96 *
      C_se)]
    final_pred[, AUROC_1yr_fmt := sprintf("%.3f (%.3f, %.3f)", AUROC_1yr, AUROC_1yr_lo, AUROC_1yr_hi)]
    final_pred[, AUROC_3yr_fmt := sprintf("%.3f (%.3f, %.3f)", AUROC_3yr, AUROC_3yr_lo, AUROC_3yr_hi)]
    final_pred[, AUROC_5yr_fmt := sprintf("%.3f (%.3f, %.3f)", AUROC_5yr, AUROC_5yr_lo, AUROC_5yr_hi)]
    saveRDS(final_pred, file = file.path(work_dir, "sec3_pred_summary_new.rds"))

    # B versus A: adding conventional liver MRI measures.
    # C versus B: incremental value of the selected radiomic panel.
    delta_summary <- rbindlist(lapply(disease_labels, function(lab) {
      rbindlist(list(cbind(data.table(Disease = lab, Scenario = "B"), get_delta_auroc(pred_pool[[lab]][["A"]],
        pred_pool[[lab]][["B"]])), cbind(data.table(Disease = lab, Scenario = "C"), get_delta_auroc(pred_pool[[lab]][["B"]],
        pred_pool[[lab]][["C"]]))), fill = TRUE)
    }), fill = TRUE)
    saveRDS(delta_summary, file = file.path(work_dir, "sec3_delta_summary_new.rds"))
  })
}
