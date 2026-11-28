# =============================================================================
# Author: Haodong Tian
# Description: Preprocess liver MRI radiomic features, remove highly
#              correlated features, and estimate associations with
#              imaging-visit covariates.
# Inputs: Water/in-phase radiomics CSVs and covariates.rds in LIVER_MRI_WORKDIR.
# Outputs: QC_liver_dat_pruned.rds, merged.rds, and MRI_covariate_associations.rds.
# Note: Comments and sensitive paths have been cleaned for journal code review.
# =============================================================================

## Pipeline overview:
## Step 0: Set the private working directory and load packages.
## Step 1: Combine water and in-phase radiomic features.
## Step 2: Winsorize numeric columns at median +/- 5 raw MAD.
## Step 3: Prune correlated features at absolute Pearson r > 0.9.
## Step 4: Merge the eligible cohort and prepare covariates.
## Step 5: Estimate feature associations with the covariates.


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
feature_names <- names(inp_liver_dat)[-1]
id_col <- "ID"

# Keep shape features from water images once; distinguish in-phase intensities/textures.
inp2 <- inp_liver_dat %>% select(-starts_with("shape_"))
inp2 <- inp2 %>% rename_with(~ paste0(.x, "_inp"), -all_of(id_col))
all_liver_dat <- wat_liver_dat %>% left_join(inp2, by = id_col)
# Use participants with complete radiomic measurements before pruning.
all_liver_dat <- na.omit(all_liver_dat)


### Step 2: Winsorize extreme values ------------------------------------------
num_cols <- names(all_liver_dat)[sapply(all_liver_dat, is.numeric)]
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
id_col <- all_liver_dat[, 1, drop = FALSE]
QC_liver_dat <- liver_feature_dat_clean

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


### Step 4: Prepare the epidemiological cohort --------------------------------
covariates <- as.data.table(readRDS(file.path(work_dir, "covariates.rds")))
merged <- merge(covariates[, .(ID, sex_Female, sex_Male, age, BMI)], as.data.table(QC_liver_dat_pruned), by = "ID")

# Retain the original median imputation for missing imaging-visit BMI.
merged$BMI[is.na(merged$BMI)] <- median(merged$BMI, na.rm = TRUE)
# Center age before constructing its quadratic term and sex interactions.
merged[, age_c := age - mean(age, na.rm = TRUE)]
merged[, age2_c := age_c^2]
saveRDS(merged, file = file.path(work_dir, "merged.rds"))


### Step 5: Covariate associations --------------------------------------------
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
