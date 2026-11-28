# =============================================================================
# Author: Haodong Tian
# Description: Relate radiomics to conventional liver MRI measures and
#              cardiometabolic traits, proteins and metabolites (Fig. 2c-f;
#              Supplementary Figs. S2-S3).
# Inputs: Prepared cohort, clinical, liver, follow-up, protein and metabolite RDS tables in
#         LIVER_MRI_WORKDIR; see README.md for column definitions.
# Outputs: Liver MRI comparison plots, association tables, protein/NMR summaries,
#          and BMI-versus-WHR comparisons in the private working directory.
# Note: Comments and sensitive paths have been cleaned for journal code review.
# =============================================================================

## Pipeline overview:
## Step 0: Set the private working directory and load packages.
## Step 1: Join the prepared cohort and clinical traits.
## Step 2: Compare radiomics with conventional liver volume and fat (Fig. 2c-d).
## Step 3: Estimate clinical-trait associations (Fig. 2e).
## Step 4: Estimate protein associations, then adjust for liver fat (Fig. 2f; Fig. S3).
## Step 5: Estimate NMR associations, with/without liver-fat adjustment (Fig. S3).
## Step 6: Compare BMI- and WHR-adjusted clinical associations (Fig. S2).


### Step 0: Working directory and packages ------------------------------------
required_path <- function(name) {
  value <- Sys.getenv(name, unset = "")
  if (!nzchar(value))
    stop("Set ", name, " to your authorized input/work path.")
  path.expand(value)
}
work_dir <- normalizePath(required_path("LIVER_MRI_WORKDIR"), mustWork = TRUE)

library(data.table)


### Step 1: Prepare clinical-trait inputs -------------------------------------
clinical_dat <- as.data.table(readRDS(file.path(work_dir, "clinical_dat.rds")))
surv_dat <- as.data.table(readRDS(file.path(work_dir, "surv_dat.rds")))
liver_dat <- readRDS(file.path(work_dir, "liver_dat.rds"))
names(liver_dat) <- c("ID", "liver_fat", "liver_iron", "liver_volume")
merged <- readRDS(file.path(work_dir, "merged.rds"))
DT <- as.data.table(merged)
if ("sex_Male" %in% names(DT)) DT[, sex_Male := NULL]
if (!("age_c" %in% names(DT))) DT[, age_c := age - mean(age, na.rm = TRUE)]
if (!("age2_c" %in% names(DT))) DT[, age2_c := age_c^2]
liver_dat <- as.data.table(liver_dat)
clinical_dat <- as.data.table(clinical_dat)
# Prevalence is defined at the imaging visit, consistently with the survival input.
disease_dat <- surv_dat[, .(ID, CAD = prev_i2_Coronary_Artery_Disease_INTERMEDIATE, T2D = prev_i2_Diabetes_Type_2)]
disease_dat <- as.data.table(disease_dat)

# Map each trait to its prepared source table; ID is the common join key.
var_src <- list(liver_fat = liver_dat, liver_iron = liver_dat, liver_volume = liver_dat, LDL_C = clinical_dat,
  HDL_C = clinical_dat, TG = clinical_dat, Lpa = clinical_dat, HbA1c = clinical_dat, MASLD = clinical_dat, SBP = clinical_dat,
  DBP = clinical_dat, Smoking = clinical_dat, WHR = clinical_dat, CAD = disease_dat, T2D = disease_dat)
variable_names <- c("liver_fat", "liver_iron", "liver_volume", "LDL_C", "HDL_C", "TG", "Lpa", "HbA1c", "MASLD",
  "SBP", "DBP", "CAD", "T2D")
liver_features <- setdiff(names(DT), c("ID", "sex_Female", "age", "BMI", "age_c", "age2_c", variable_names))

### Step 2: Conventional liver MRI comparisons (Fig. 2c-d) ---------------------
# These are the original descriptive comparisons, without covariate adjustment
# or the clinical-trait outlier exclusion used in the regression analysis below.
d_volume <- merge(DT, liver_dat[, .(ID, liver_volume)], by = "ID")
pdf(file.path(work_dir, "Fig2c_liver_volume.pdf"), width = 4, height = 4)
plot(d_volume$shape_SurfaceArea, d_volume$liver_volume,
  xlab = "shape_SurfaceArea", ylab = "Liver volume", pch = 16, cex = 0.3,
  col = rgb(0, 0, 0, 0.8),
  xlim = c(10000, max(d_volume$shape_SurfaceArea - 800, na.rm = TRUE)),
  ylim = c(0.7, 2.8))
dev.off()

d_fat <- merge(DT, liver_dat[, .(ID, liver_fat)], by = "ID")
# Water/in-phase intensity contrast: 100 * (1 - mean_water / mean_inphase).
intensity_contrast <- 100 * (d_fat$firstorder_Mean_inp - d_fat$firstorder_Mean) /
  d_fat$firstorder_Mean_inp
pdf(file.path(work_dir, "Fig2d_liver_fat.pdf"), width = 4, height = 4)
plot(intensity_contrast, d_fat$liver_fat,
  xlab = "100 * (1 - mean_water / mean_inphase)", ylab = "Liver fat (PDFF)",
  pch = 16, cex = 0.5, col = rgb(0, 0, 0, 0.8), xlim = c(-10, 40), ylim = c(0, 40))
abline(0, 1, col = "red")
dev.off()


### Step 3: Clinical-trait associations (Fig. 2e) ------------------------------
is_continuous <- function(v) is.numeric(v) && length(unique(na.omit(v))) > 2
# Apply the original outlier rule to continuous clinical traits.
keep_by_median_mad <- function(x, k = 5) {
  med <- median(x, na.rm = TRUE)
  md <- mad(x, na.rm = TRUE)
  if (!is.finite(md) || md == 0)
    return(!is.na(x))
  lo <- med - k * md
  hi <- med + k * md
  (x >= lo | is.na(x)) & (x <= hi | is.na(x))
}

# For each trait-feature pair, fit the age, sex and BMI-adjusted linear model.
results_long <- rbindlist(lapply(variable_names, function(vn) {
  DT_current_trait <- var_src[[vn]][, .(ID, tmp = get(vn))]
  setnames(DT_current_trait, "tmp", vn)
  d0 <- merge(DT, DT_current_trait, by = "ID", all = FALSE)
  d0 <- d0[!is.na(get(vn))]
  if (nrow(d0) && is_continuous(d0[[vn]])) {
    ok <- keep_by_median_mad(d0[[vn]], k = 5)
    d0 <- d0[ok]
  }
  cat(paste0("current trait: ", vn, " | the final total sample size is: ", nrow(d0), "\n"))
  r_each <- rbindlist(lapply(liver_features, function(feat) {
    cols <- c(feat, vn, "age_c", "age2_c", "sex_Female", "BMI")
    d <- d0[, ..cols]
    keep <- complete.cases(d)
    if (sum(keep) < 10) {
      return(data.table(Feature = feat, Variable = vn, N = sum(keep), Beta = NA_real_, SE = NA_real_, t = NA_real_,
        p = NA_real_, Direction = NA_character_))
    }
    d <- d[keep]
    fml <- as.formula(paste0(feat, " ~ ", vn, " + age_c + age2_c + sex_Female + age_c:sex_Female + age2_c:sex_Female + BMI"))
    fit <- try(lm(fml, data = d), silent = TRUE)
    if (inherits(fit, "try-error")) {
      return(data.table(Feature = feat, Variable = vn, N = nrow(d), Beta = NA_real_, SE = NA_real_, t = NA_real_,
        p = NA_real_, Direction = NA_character_))
    }
    s <- summary(fit)$coefficients
    if (!(vn %in% rownames(s))) {
      return(data.table(Feature = feat, Variable = vn, N = nrow(d), Beta = NA_real_, SE = NA_real_, t = NA_real_,
        p = NA_real_, Direction = NA_character_))
    }
    beta <- s[vn, "Estimate"]
    se <- s[vn, "Std. Error"]
    tt <- s[vn, "t value"]
    pv <- s[vn, "Pr(>|t|)"]
    dirc <- ifelse(is.na(beta), NA_character_, ifelse(beta > 0, "+", ifelse(beta < 0, "-", "0")))
    data.table(Feature = feat, Variable = vn, N = nrow(d), Beta = beta, SE = se, t = tt, p = pv, Direction = dirc)
  }))
  return(r_each)
}))
# Correct across the clinical trait-feature tests in this analysis.
results_long[, p_adj := p.adjust(p, method = "bonferroni")]
results_long[, Signif := !is.na(p_adj) & p_adj < 0.05]
results_long[, DirCat := fifelse(Signif & Direction == "+", "pos", fifelse(Signif & Direction == "-", "neg",
  NA_character_))]

saveRDS(results_long, file.path(work_dir, "phe_corr_results_long.rds"))


### Step 4: Plasma proteins (Fig. 2f; Supplementary Fig. S3) --------------------
protein_dat <- readRDS(file.path(work_dir, "protein_dat.rds"))
# The first two columns contain the identifier and metadata, not protein values.
protein_names <- names(protein_dat)[3:ncol(protein_dat)]
DT <- as.data.table(merged)
if ("sex_Male" %in% names(DT)) DT[, sex_Male := NULL]
if (!("age_c" %in% names(DT))) DT[, age_c := age - mean(age, na.rm = TRUE)]
if (!("age2_c" %in% names(DT))) DT[, age2_c := age_c^2]
liver_features <- setdiff(names(DT), c("ID", "sex_Female", "age", "BMI", "age_c", "age2_c"))
prot_dt <- as.data.table(protein_dat)[, c("eid", protein_names), with = FALSE]
setnames(prot_dt, "eid", "ID")
DT_prot <- merge(DT, prot_dt, by = "ID")

# Exclude protein outliers and fit one adjusted model per protein-feature pair.
results_prot <- rbindlist(lapply(seq_along(protein_names), function(i) {
  pn <- protein_names[i]
  cat(i, "")
  x <- DT_prot[[pn]]
  keep <- !is.na(x)
  med <- median(x, na.rm = TRUE)
  md <- mad(x, na.rm = TRUE)
  if (is.finite(md) && md > 0)
    keep <- keep & x >= (med - 5 * md) & x <= (med + 5 * md)
  if (sum(keep) < 50)
    return(NULL)
  d <- DT_prot[keep]
  rbindlist(lapply(liver_features, function(feat) {
    fml <- as.formula(paste0(feat, " ~ `", pn, "` + age_c + I(age2_c) + sex_Female + age_c:sex_Female + I(age2_c):sex_Female + BMI"))
    fit <- try(lm(fml, data = d), silent = TRUE)
    if (inherits(fit, "try-error"))
      return(NULL)
    s <- summary(fit)$coefficients
    rn <- grep(pn, rownames(s), fixed = TRUE, value = TRUE)
    if (!length(rn))
      return(NULL)
    data.table(Feature = feat, Variable = pn, N = nobs(fit), Beta = s[rn[1], "Estimate"], SE = s[rn[1], "Std. Error"],
      t = s[rn[1], "t value"], p = s[rn[1], "Pr(>|t|)"], Direction = fifelse(s[rn[1], "Estimate"] > 0, "+",
        "-"))
  }))
}))
results_prot[, p_adj := p.adjust(p, method = "bonferroni")]
liver_dat <- as.data.table(readRDS(file.path(work_dir, "liver_dat.rds")))
names(liver_dat) <- c("ID", "liver_fat", "liver_iron", "liver_volume")

## Additional adjustment for liver fat ----------------------------------------
DT_prot_fat <- merge(DT_prot, liver_dat[, .(ID, liver_fat)], by = "ID")
DT_prot_fat <- DT_prot_fat[!is.na(liver_fat)]
results_prot_adjfat <- rbindlist(lapply(seq_along(protein_names), function(i) {
  pn <- protein_names[i]
  cat(i, "")
  x <- DT_prot_fat[[pn]]
  keep <- !is.na(x)
  med <- median(x, na.rm = TRUE)
  md <- mad(x, na.rm = TRUE)
  if (is.finite(md) && md > 0)
    keep <- keep & x >= (med - 5 * md) & x <= (med + 5 * md)
  if (sum(keep) < 50)
    return(NULL)
  d <- DT_prot_fat[keep]
  rbindlist(lapply(liver_features, function(feat) {
    fml <- as.formula(paste0(feat, " ~ `", pn, "` + age_c + I(age2_c) + sex_Female + age_c:sex_Female + I(age2_c):sex_Female + BMI + liver_fat"))
    fit <- try(lm(fml, data = d), silent = TRUE)
    if (inherits(fit, "try-error"))
      return(NULL)
    s <- summary(fit)$coefficients
    rn <- grep(pn, rownames(s), fixed = TRUE, value = TRUE)
    if (!length(rn))
      return(NULL)
    data.table(Feature = feat, Variable = pn, N = nobs(fit), Beta = s[rn[1], "Estimate"], SE = s[rn[1], "Std. Error"],
      t = s[rn[1], "t value"], p = s[rn[1], "Pr(>|t|)"], Direction = fifelse(s[rn[1], "Estimate"] > 0, "+",
        "-"))
  }))
}))
results_prot_adjfat[, p_adj := p.adjust(p, method = "bonferroni")]

saveRDS(results_prot, file.path(work_dir, "UKB_PPP_MRI.rds"))
saveRDS(results_prot_adjfat, file.path(work_dir, "UKB_PPP_MRI_adjPDFF.rds"))

# Supplementary Fig. S3: breadth and strongest association for each protein.
prot_summary <- results_prot[, .(
  min_p = min(p), n_sig = sum(p_adj < 0.05),
  top_feat = Feature[which.min(p)], top_t = t[which.min(p)]
), by = Variable]
prot_summary[, neglog10p := -log10(min_p)]

# Fig. 2f: compare the number of significant features before/after PDFF adjustment.
s1 <- results_prot[p_adj < 0.05, .(n_base = .N), by = Variable]
s2 <- results_prot_adjfat[p_adj < 0.05, .(n_adjfat = .N), by = Variable]
protein_comparison <- merge(s1, s2, by = "Variable", all = TRUE)
protein_comparison[is.na(n_base), n_base := 0L]
protein_comparison[is.na(n_adjfat), n_adjfat := 0L]
protein_comparison[, dist_to_diag := n_base - n_adjfat]
# The original labels prioritize proteins with at least ten base-model associations.
near_diag <- head(protein_comparison[n_base >= 10][order(dist_to_diag)], 10)
far_diag <- head(protein_comparison[n_base >= 10][order(-dist_to_diag)], 10)
highlight <- rbind(near_diag[, Profile := "Preserved"], far_diag[, Profile := "Attenuated"])
saveRDS(list(Association_summary = prot_summary, PDFF_comparison = protein_comparison,
  Labels = highlight), file.path(work_dir, "MRI_protein_summary.rds"))


### Step 5: NMR metabolites (Supplementary Fig. S3) ----------------------------
metab_dat <- as.data.table(readRDS(file.path(work_dir, "metabolite_dat.rds")))
# Use baseline NMR measurements only.
metab_dat <- metab_dat[visit_index == 0]
metab_names <- setdiff(names(metab_dat), c("eid", "visit_index"))
DT <- as.data.table(merged)
if ("sex_Male" %in% names(DT)) DT[, sex_Male := NULL]
if (!("age_c" %in% names(DT))) DT[, age_c := age - mean(age, na.rm = TRUE)]
if (!("age2_c" %in% names(DT))) DT[, age2_c := age_c^2]
liver_features <- setdiff(names(DT), c("ID", "sex_Female", "age", "BMI", "age_c", "age2_c"))
DT <- DT[, c("ID", "sex_Female", "age", "BMI", "age_c", "age2_c", liver_features), with = FALSE]
metab_dt <- as.data.table(metab_dat)[, c("eid", metab_names), with = FALSE]
setnames(metab_dt, "eid", "ID")
DT_metab <- merge(DT, metab_dt, by = "ID")

# Apply the same outlier and covariate-adjustment workflow to each metabolite.
results_metab <- rbindlist(lapply(seq_along(metab_names), function(i) {
  mn <- metab_names[i]
  cat(i, " ")
  x <- DT_metab[[mn]]
  keep <- !is.na(x)
  med <- median(x, na.rm = TRUE)
  md <- mad(x, na.rm = TRUE)
  if (is.finite(md) && md > 0)
    keep <- keep & x >= (med - 5 * md) & x <= (med + 5 * md)
  if (sum(keep) < 50)
    return(NULL)
  d <- copy(DT_metab[keep])
  d[, metab_z := get(mn)]
  if (all(is.na(d$metab_z)) || sd(d$metab_z, na.rm = TRUE) == 0)
    return(NULL)
  rbindlist(lapply(liver_features, function(feat) {
    fit <- try(lm(as.formula(paste0("`", feat, "` ~ metab_z + age_c + I(age2_c) + sex_Female + age_c:sex_Female + I(age2_c):sex_Female + BMI")),
      data = d), silent = TRUE)
    if (inherits(fit, "try-error"))
      return(NULL)
    s <- summary(fit)$coefficients
    if (!("metab_z" %in% rownames(s)))
      return(NULL)
    data.table(Feature = feat, Variable = mn, N = nobs(fit), Beta = s["metab_z", "Estimate"], SE = s["metab_z",
      "Std. Error"], t = s["metab_z", "t value"], p = s["metab_z", "Pr(>|t|)"], Direction = fifelse(s["metab_z",
      "Estimate"] > 0, "+", "-"))
  }), fill = TRUE)
}), fill = TRUE)
results_metab[, `:=`(p_bonf = p.adjust(p, method = "bonferroni"), p_fdr = p.adjust(p, method = "fdr"))]

## Additional adjustment for liver fat ----------------------------------------
DT_metab_fat <- merge(DT_metab, liver_dat[, .(ID, liver_fat)], by = "ID")
DT_metab_fat <- DT_metab_fat[!is.na(liver_fat)]
results_metab_adjfat <- rbindlist(lapply(seq_along(metab_names), function(i) {
  mn <- metab_names[i]
  cat(i, " ")
  x <- DT_metab_fat[[mn]]
  keep <- !is.na(x)
  med <- median(x, na.rm = TRUE)
  md <- mad(x, na.rm = TRUE)
  if (is.finite(md) && md > 0)
    keep <- keep & x >= (med - 5 * md) & x <= (med + 5 * md)
  if (sum(keep) < 50)
    return(NULL)
  d <- copy(DT_metab_fat[keep])
  d[, metab_z := get(mn)]
  if (all(is.na(d$metab_z)) || sd(d$metab_z, na.rm = TRUE) == 0)
    return(NULL)
  rbindlist(lapply(liver_features, function(feat) {
    fit <- try(lm(as.formula(paste0("`", feat, "` ~ metab_z + age_c + I(age2_c) + sex_Female + age_c:sex_Female + I(age2_c):sex_Female + BMI + liver_fat")),
      data = d), silent = TRUE)
    if (inherits(fit, "try-error"))
      return(NULL)
    s <- summary(fit)$coefficients
    if (!("metab_z" %in% rownames(s)))
      return(NULL)
    data.table(Feature = feat, Variable = mn, N = nobs(fit), Beta = s["metab_z", "Estimate"], SE = s["metab_z",
      "Std. Error"], t = s["metab_z", "t value"], p = s["metab_z", "Pr(>|t|)"], Direction = fifelse(s["metab_z",
      "Estimate"] > 0, "+", "-"))
  }), fill = TRUE)
}), fill = TRUE)
results_metab_adjfat[, p_bonf := p.adjust(p, method = "bonferroni")]

saveRDS(results_metab, file.path(work_dir, "UKB_NMR_MRI.rds"))
saveRDS(results_metab_adjfat, file.path(work_dir, "UKB_NMR_MRI_adjPDFF.rds"))

# Supplementary Fig. S3: summarize association breadth and minimum P per metabolite.
metab_summary <- results_metab[, .(
  min_p = min(p), n_sig_bonf = sum(p_bonf < 0.05),
  top_feat = Feature[which.min(p)], top_t = t[which.min(p)]
), by = Variable]
metab_summary[, neglog10p := -log10(min_p)]
saveRDS(metab_summary, file.path(work_dir, "MRI_metabolite_summary.rds"))

### Step 6: BMI versus WHR (Supplementary Fig. S2) -----------------------------
DT <- as.data.table(merged)
if ("sex_Male" %in% names(DT)) DT[, sex_Male := NULL]
if (!("age_c" %in% names(DT))) DT[, age_c := age - mean(age, na.rm = TRUE)]
if (!("age2_c" %in% names(DT))) DT[, age2_c := age_c^2]

# Keep the outcomes and adjustment terms fixed, replacing BMI with WHR.
DT_whr <- merge(DT[, !c("BMI"), with = FALSE], clinical_dat[, .(ID, WHR)], by = "ID", all.x = TRUE)
results_long_whr <- rbindlist(lapply(variable_names, function(vn) {
  DT_current_trait <- var_src[[vn]][, .(ID, tmp = get(vn))]
  setnames(DT_current_trait, "tmp", vn)
  d0 <- merge(DT_whr, DT_current_trait, by = "ID", all = FALSE)
  d0 <- d0[!is.na(get(vn))]
  if (nrow(d0) && is_continuous(d0[[vn]])) {
    ok <- keep_by_median_mad(d0[[vn]], k = 5)
    d0 <- d0[ok]
  }
  cat(paste0("[WHR] current trait: ", vn, " | N=", nrow(d0), "\n"))
  rbindlist(lapply(liver_features, function(feat) {
    cols <- c(feat, vn, "age_c", "age2_c", "sex_Female", "WHR")
    d <- d0[, ..cols]
    keep <- complete.cases(d)
    if (sum(keep) < 10)
      return(data.table(Feature = feat, Variable = vn, N = sum(keep), Beta = NA_real_, SE = NA_real_, t = NA_real_,
        p = NA_real_, Direction = NA_character_))
    d <- d[keep]
    fml <- as.formula(paste0(feat, " ~ ", vn, " + age_c + age2_c + sex_Female + age_c:sex_Female + age2_c:sex_Female + WHR"))
    fit <- try(lm(fml, data = d), silent = TRUE)
    if (inherits(fit, "try-error"))
      return(data.table(Feature = feat, Variable = vn, N = nrow(d), Beta = NA_real_, SE = NA_real_, t = NA_real_,
        p = NA_real_, Direction = NA_character_))
    s <- summary(fit)$coefficients
    if (!(vn %in% rownames(s)))
      return(data.table(Feature = feat, Variable = vn, N = nrow(d), Beta = NA_real_, SE = NA_real_, t = NA_real_,
        p = NA_real_, Direction = NA_character_))
    beta <- s[vn, "Estimate"]
    se <- s[vn, "Std. Error"]
    tt <- s[vn, "t value"]
    pv <- s[vn, "Pr(>|t|)"]
    dirc <- ifelse(is.na(beta), NA_character_, ifelse(beta > 0, "+", ifelse(beta < 0, "-", "0")))
    data.table(Feature = feat, Variable = vn, N = nrow(d), Beta = beta, SE = se, t = tt, p = pv, Direction = dirc)
  }))
}))

# Save the sensitivity estimates for comparison with the main clinical results.
saveRDS(results_long_whr, file = file.path(work_dir, "phe_corr_results_long_whr.rds"))

# Match the same feature-trait pairs for the t-value comparison in Fig. S2.
cmp <- merge(results_long[, .(Feature, Variable, t_bmi = t)],
  results_long_whr[, .(Feature, Variable, t_whr = t)], by = c("Feature", "Variable"))
saveRDS(cmp, file.path(work_dir, "MRI_BMI_WHR_comparison.rds"))
