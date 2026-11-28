# =============================================================================
# Author: Haodong Tian
# Description: Characterize liver radiomic distributions, winsorize and prune
#              features, run overall/category-specific PCA, and assess BMI
#              associations (Fig. 2a-b; Epidemiological analysis Methods).
# Inputs: Water/in-phase radiomics CSVs and covariates.rds in LIVER_MRI_WORKDIR.
# Outputs: Skewness/QC/PCA summaries, QC_liver_dat_pruned.rds, merged.rds,
#          and MRI_covariate_associations.rds in the private working directory.
# Note: Comments and sensitive paths have been cleaned for journal code review.
# =============================================================================

## Pipeline overview:
## Step 0: Set the private working directory and load packages.
## Step 1: Combine water and in-phase radiomic features.
## Step 2: Compare skewness before/after winsorization at median +/- 5 raw MAD.
## Step 3: Prune correlated features at absolute Pearson r > 0.9.
## Step 4: Run overall and category-specific PCA (Fig. 2b).
## Step 5: Merge the eligible cohort and prepare covariates.
## Step 6: Estimate BMI and other covariate associations (Methods).
## Step 7: Summarize prepared cohort characteristics, when supplied (Table S6).


### Step 0: Working directory and packages ------------------------------------
required_path <- function(name) {
  value <- Sys.getenv(name, unset = "")
  if (!nzchar(value))
    stop("Set ", name, " to your authorized input/work path.")
  path.expand(value)
}
work_dir <- normalizePath(required_path("LIVER_MRI_WORKDIR"), mustWork = TRUE)

library(data.table)
library(dplyr)


### Step 1: Combine the two image contrasts -----------------------------------
wat_liver_dat <- read.csv(file.path(work_dir, "liver_radiomics_wat.csv"))
inp_liver_dat <- read.csv(file.path(work_dir, "liver_radiomics_inp.csv"))
# Remove the exported row-index column; ID remains the matching key.
wat_liver_dat <- wat_liver_dat[, -1]
inp_liver_dat <- inp_liver_dat[, -1]
id_col <- "ID"

# Keep shape features from water images once; distinguish in-phase intensities/textures.
inp2 <- inp_liver_dat %>% select(-starts_with("shape_"))
inp2 <- inp2 %>% rename_with(~ paste0(.x, "_inp"), -all_of(id_col))
all_liver_dat <- wat_liver_dat %>% left_join(inp2, by = id_col)
# Use participants with complete radiomic measurements before pruning.
all_liver_dat <- na.omit(all_liver_dat)


### Step 2: Skewness and winsorization (Fig. 2a) -------------------------------

## Skewness before winsorization ---------------------------------------------
# Exclude the ID column and use the original moments::skewness estimator.
original_skewness <- sapply(
  all_liver_dat[, -1, drop = FALSE], moments::skewness, na.rm = TRUE
)
# Retain the original convention for non-finite estimates (e.g., constant features).
original_skewness[!is.finite(original_skewness)] <- 0

## Winsorization at median +/- 5 raw MAD --------------------------------------
num_cols <- setdiff(names(all_liver_dat)[sapply(all_liver_dat, is.numeric)], "ID")
k <- 5
outlier_report <- data.frame(Feature = num_cols, Count = 0, Percentage = 0)
liver_feature_dat_clean <- all_liver_dat
for (i in seq_along(num_cols)) {
  col_name <- num_cols[i]
  x <- all_liver_dat[[col_name]]
  med <- median(x, na.rm = TRUE)
  # Use unscaled MAD here, rather than the default scaling in R mad().
  mad_raw <- median(abs(x - med), na.rm = TRUE)
  if (!is.na(mad_raw) && mad_raw != 0) {
    upper_limit <- med + k * mad_raw
    lower_limit <- med - k * mad_raw
    high_idx <- which(x > upper_limit)
    low_idx <- which(x < lower_limit)
    total_outliers <- length(high_idx) + length(low_idx)
    outlier_report$Count[i] <- total_outliers
    outlier_report$Percentage[i] <- (total_outliers / length(x)) * 100
    x[high_idx] <- upper_limit
    x[low_idx] <- lower_limit
    liver_feature_dat_clean[[col_name]] <- x
  }
}
QC_liver_dat <- liver_feature_dat_clean


## Skewness after winsorization ----------------------------------------------
QCskewness <- sapply(
  QC_liver_dat[, -1, drop = FALSE], moments::skewness, na.rm = TRUE
)
QCskewness[!is.finite(QCskewness)] <- 0

# Align the before/after estimates by feature and rank by original absolute skewness.
skew_summary <- data.frame(
  feature = names(original_skewness),
  original_skewness = as.numeric(original_skewness),
  QCskewness = as.numeric(QCskewness[names(original_skewness)])
)
skew_summary <- skew_summary[order(-abs(skew_summary$original_skewness)), ]

# Compare with the liver-PDFF reference value reported in the current manuscript.
pdff_skewness_reference <- 2.819
print(data.frame(
  Stage = c("Before winsorization", "After winsorization"),
  N_features = nrow(skew_summary),
  N_above_PDFF_reference = c(
    sum(abs(skew_summary$original_skewness) > pdff_skewness_reference),
    sum(abs(skew_summary$QCskewness) > pdff_skewness_reference)
  )
))
print(lapply(skew_summary[c("original_skewness", "QCskewness")], summary))

# Use the original radiomic classes and absolute-skewness bins for Fig. 2a.
skew_summary$cat <- "Texture"
skew_summary$cat[grepl("^shape_", skew_summary$feature)] <- "Shape"
skew_summary$cat[grepl("^firstorder_", skew_summary$feature)] <- "First Order"
skew_summary$bins <- cut(
  abs(skew_summary$original_skewness), breaks = c(0, 1, 2, 3, 5, 10, Inf),
  labels = c("[0,1]", "(1,2]", "(2,3]", "(3,5]", "(5,10]", "10+"),
  include.lowest = TRUE
)
print(table(skew_summary$cat, skew_summary$bins))
print(data.frame(Mean_percentage_winsorized = mean(outlier_report$Percentage)))
saveRDS(skew_summary, file.path(work_dir, "MRI_skewness_summary.rds"))
saveRDS(outlier_report, file.path(work_dir, "MRI_winsorization_summary.rds"))

### Step 3: Remove highly correlated features ---------------------------------
prune_corr <- function(dat, cutoff = 0.9, id_col = 1, method = "pearson") {
  X <- dat[, -id_col, drop = FALSE]
  X[] <- lapply(X, function(v) suppressWarnings(as.numeric(v)))
  nzv <- sapply(X, function(v) sd(v, na.rm = TRUE) > 0)
  if (any(!nzv))
    X <- X[, nzv, drop = FALSE]
  # Repeatedly remove one feature from the most strongly correlated pair.
  repeat {
    cat("-")
    C <- suppressWarnings(cor(X, use = "pairwise.complete.obs", method = method))
    A <- abs(C)
    diag(A) <- 0
    mx <- max(A, na.rm = TRUE)
    if (!is.finite(mx) || mx <= cutoff)
      break
    ij <- which(A == mx, arr.ind = TRUE)[1, ]
    # Drop the member with the higher mean absolute correlation to other features.
    m_i <- mean(A[ij[1], ], na.rm = TRUE)
    m_j <- mean(A[, ij[2]], na.rm = TRUE)
    drop <- colnames(X)[if (m_i >= m_j)
      ij[1]
    else ij[2]]
    X <- X[, setdiff(colnames(X), drop), drop = FALSE]
  }
  out <- data.frame(dat[, id_col, drop = FALSE], X, check.names = FALSE)
  names(out)[1] <- names(dat)[id_col]
  out
}

# Apply the same pruning threshold to the combined feature panel.
QC_liver_dat_pruned <- prune_corr(QC_liver_dat, cutoff = 0.9)
saveRDS(QC_liver_dat_pruned, file.path(work_dir, "QC_liver_dat_pruned.rds"))

# Report the retained panel by class and contrast (Supplementary Fig. S1).
retained <- setdiff(names(QC_liver_dat_pruned), "ID")
print(data.frame(
  Total = length(retained),
  Shape = sum(grepl("^shape_", retained)),
  Water_nonshape = sum(!grepl("^shape_|_inp$", retained)),
  Inphase_nonshape = sum(grepl("_inp$", retained))
))


### Step 4: Overall and category-specific PCA (Fig. 2b) ------------------------
# Follow the original analysis: complete cases, then standardize each feature.
# PCA describes the winsorized, pruned panel before merging clinical covariates.
shape_cols <- grep("^shape_", names(QC_liver_dat_pruned), value = TRUE)
firstorder_cols <- grep("^firstorder_", names(QC_liver_dat_pruned), value = TRUE)
texture_cols <- setdiff(retained, c(shape_cols, firstorder_cols))

run_pca <- function(cols, dat = QC_liver_dat_pruned) {
  X <- as.matrix(dat[, cols, drop = FALSE])
  keep <- complete.cases(X)
  Xs <- scale(X[keep, , drop = FALSE])
  pca <- prcomp(Xs, center = FALSE, scale. = FALSE)
  ev <- pca$sdev^2
  cum <- cumsum(ev) / sum(ev)
  k80 <- which(cum >= 0.8)[1]
  list(ev = ev, cum = cum, k80 = k80, p = length(cols), n = sum(keep))
}

res_all <- run_pca(retained)
res_shape <- run_pca(shape_cols)
res_firstorder <- run_pca(firstorder_cols)
res_texture <- run_pca(texture_cols)

# Fig. 2b uses the first 20 eigenvalues and cumulative variance across all PCs.
k <- min(20L, length(res_all$ev))
pca_scree <- data.frame(PC = seq_len(k), Eigenvalue = res_all$ev[seq_len(k)],
  Cumulative_variance = res_all$cum[seq_len(k)])

# Effective dimensionality = PCs needed for 80% variance / features in the class.
summary_dim <- data.frame(
  Category = c("Shape", "First-order", "Texture"),
  n_features = c(res_shape$p, res_firstorder$p, res_texture$p),
  n_samples = c(res_shape$n, res_firstorder$n, res_texture$n),
  PC_for_80 = c(res_shape$k80, res_firstorder$k80, res_texture$k80)
)
summary_dim$Relative_dimension <- summary_dim$PC_for_80 / summary_dim$n_features
print(pca_scree)
print(summary_dim)
saveRDS(list(All = res_all, Shape = res_shape, First_order = res_firstorder,
  Texture = res_texture, Scree = pca_scree, Effective_dimension = summary_dim),
  file.path(work_dir, "MRI_PCA.rds"))


### Step 5: Prepare the epidemiological cohort --------------------------------
covariates <- as.data.table(readRDS(file.path(work_dir, "covariates.rds")))
merged <- merge(covariates[, .(ID, sex_Female, sex_Male, age, BMI)], as.data.table(QC_liver_dat_pruned), by = "ID")

# Retain the original median imputation for missing imaging-visit BMI.
merged$BMI[is.na(merged$BMI)] <- median(merged$BMI, na.rm = TRUE)
# Center age before constructing its quadratic term and sex interactions.
merged[, age_c := age - mean(age, na.rm = TRUE)]
merged[, age2_c := age_c^2]
saveRDS(merged, file = file.path(work_dir, "merged.rds"))


### Step 6: BMI and other covariate associations (Methods) ---------------------
feature_names <- setdiff(names(merged), c("ID", "sex_Female", "sex_Male", "age", "age_c", "age2_c", "BMI"))
# Fit each MRI feature separately using the same age, sex and BMI adjustment.
complete_results <- rbindlist(lapply(feature_names, function(feat) {
  f <- as.formula(paste0(feat, " ~ age_c + I(age2_c) + sex_Female + ", "age_c:sex_Female + I(age2_c):sex_Female + BMI"))
  fit <- lm(f, data = merged)
  s <- summary(fit)$coefficients
  data.table(Feature = feat, Predictor = rownames(s), Estimate = s[, "Estimate"], StdError = s[, "Std. Error"],
    t_value = s[, "t value"], p_value = s[, "Pr(>|t|)"])
}))

saveRDS(complete_results, file.path(work_dir, "MRI_covariate_associations.rds"))


### Step 7: Cohort characteristics (Supplementary Table S6) --------------------
# This descriptive section uses a separate, prepared comparison table if supplied.
# in_mri_cohort identifies the cohort used in Table S6; *_i0 and *_i2 contain
# processed baseline/imaging measurements, including binary category indicators.
# It does not alter the cohort used in the radiomic analyses above.
cohort_file <- file.path(work_dir, "cohort_characteristics.rds")
if (file.exists(cohort_file)) {
  whole <- as.data.table(readRDS(cohort_file))
  mri <- whole[in_mri_cohort == 1]
  is_binary <- function(x) all(unique(x[!is.na(x)]) %in% c(0, 1))
  summarise_col <- function(dt, col) {
    x <- dt[[col]]
    x <- x[!is.na(x)]
    if (!length(x)) return(NA_character_)
    if (is_binary(x)) return(sprintf("%d (%.1f%%)", sum(x), 100 * mean(x)))
    sprintf("%.2f [%.2f]", mean(x), sd(x))
  }
  # Use the same processed characteristics as the original descriptive analysis.
  keep_cols <- intersect(names(whole), c(
    "age_i0", "BMI_i0", "sex_i0", "SBP_i0", "DBP_i0", "LDL_C_i0",
    "HDL_C_i0", "TG_i0", "Lp_a_i0", "HbA1c_i0",
    grep("^(smoking_|alcohol_|edu_years).*_i0$", names(whole), value = TRUE)
  ))
  result_table <- rbindlist(lapply(keep_cols, function(col_i0) {
    col_i2 <- sub("_i0$", "_i2", col_i0)
    data.table(
      Trait = sub("_i0$", "", col_i0),
      `MRI cohort (baseline)` = summarise_col(mri, col_i0),
      `UKB cohort (baseline)` = summarise_col(whole, col_i0),
      `MRI cohort (imaging visit)` = if (col_i2 %in% names(mri))
        summarise_col(mri, col_i2) else NA_character_
    )
  }))
  saveRDS(result_table, file.path(work_dir, "cohort_characteristics_summary.rds"))
}
