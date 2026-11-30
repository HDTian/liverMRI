Covariate-adjusted phenotypic correlations of liver MRI features

File: MRI_phenotypic_correlation_RINT_adjusted.csv
Rows and columns: 200 liver MRI radiomic features; the first column contains row labels.
Processing: Each feature was rank-inverse-normal transformed using the Blom formula
qnorm((rank - 3/8)/(N + 1/4)), with average ranks for ties, then regressed on the covariates.
Covariates: age, sex, age squared, age-by-sex, age-squared-by-sex, genotyping array
(categorical), and genetic ancestry principal components 1-10.
Matrix entries are Pearson correlations between the resulting regression residuals.
All features and covariates were complete in this sample. No imputation or additional
winsorization was applied. Individual-level phenotypes, residuals and IDs are not included.
Feature names match the deposited GWAS files. The suffix _inp denotes in-phase images;
non-shape features without this suffix come from water images. Shape features describe liver geometry.
