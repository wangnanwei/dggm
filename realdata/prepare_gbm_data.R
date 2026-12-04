## Prepare the REMBRANDT GBM co-expression QTL data
## Source: Kim & Zhang (SparseCovReg), https://github.com/rakheon/SparseCovReg
##   raw files recovered from git history (commit c8d0122^, data/GBMdata/)
## Follows the preprocessing in SparseCovReg/code/data_analysis.R
##
## Output (gbm_clean.RData):
##   Y_raw   178 x 73  log-expression of KEGG glioma-pathway genes (GBM only)
##   Y_resid 178 x 73  Y_raw residualised on Z by multi-response lasso, then scaled
##                     (this is what the paper feeds to the covariance regression)
##   Z       178 x 120 118 local SNPs (0 = hom. major, 1 = otherwise) + age + gender (1 = female)
##   genes   data.frame of gene symbol / Entrez ID / description
##   ids     patient IDs

dir_raw <- file.path(Sys.getenv("DGGM_ROOT", "."), "realdata", "GBMdata")
dir_out <- dirname(dir_raw)

load(file.path(dir_raw, "expData_73.RData"))   # expData  401 x 73
load(file.path(dir_raw, "SNPdata4.RData"))     # SNPdata  401 x 118 (0/1/2 minor-allele count)
load(file.path(dir_raw, "SNPname.RData"))      # names    118 rsIDs
load(file.path(dir_raw, "final_id.RData"))     # final_id 401 patient IDs

genes <- read.csv(file.path(dir_raw, "gene names.csv"), header = FALSE,
                  col.names = c("symbol", "entrez", "description"), strip.white = TRUE)
genes <- genes[-c(13, 14), ]                   # as in original script: 75 rows -> 73 genes
cli <- read.csv(file.path(dir_raw, "clinical.data.csv"), header = TRUE)

## align clinical info to expression/SNP rows
demo <- cli[match(final_id, cli$SUBJECT_ID), c("SUBJECT_ID", "DISEASE_TYPE", "AGE_RANGE", "GENDER")]
stopifnot(identical(demo$SUBJECT_ID, final_id))

## age: lower bound of 5-year band (NB: "10-14" was Excel-mangled to "14-Oct" in the csv)
age <- suppressWarnings(as.numeric(substr(demo$AGE_RANGE, 1, 2)))
gender <- ifelse(demo$GENDER == "FEMALE", 1, ifelse(demo$GENDER == "MALE", 0, NA))

Y <- expData; colnames(Y) <- genes$symbol
Z <- SNPdata; Z[Z == 2] <- 1; colnames(Z) <- names      # dominant coding
Z <- cbind(Z, age = age, gender = gender)

## impute missing age/gender (paper uses mice, m = 1, seed = 1, on all 401 patients)
if (requireNamespace("mice", quietly = TRUE)) {
  zz <- data.frame(Z[, 1:118], age = factor(age), gender = factor(gender))
  imp <- mice::mice(zz, m = 1, seed = 1, printFlag = FALSE)
  Z[is.na(age), "age"] <- as.numeric(as.character(imp$imp$age[, 1]))
  Z[is.na(gender), "gender"] <- as.numeric(as.character(imp$imp$gender[, 1]))
} else {
  warning("mice not installed: imputing age by median and gender by mode")
  Z[is.na(age), "age"] <- median(age, na.rm = TRUE)
  Z[is.na(gender), "gender"] <- as.numeric(names(which.max(table(gender))))
}

## keep GBM patients only
gbm <- demo$DISEASE_TYPE == "GBM"
Y_raw <- Y[gbm, ]; Z <- Z[gbm, ]; ids <- final_id[gbm]

## use the authors' imputed age/gender (from gbmdata_run.RData) so Z matches the paper exactly
ref <- new.env(); load(file.path(dir_raw, "gbmdata_run.RData"), envir = ref)
stopifnot(all.equal(unname(Z[, 1:118]), unname(ref$z[, 1:118])))
Z[, c("age", "gender")] <- ref$z[, 119:120]

## mean regression (multi-response lasso) -> residuals -> scale
Y_resid <- NULL
if (requireNamespace("glmnet", quietly = TRUE)) {
  set.seed(1)
  cvfit <- glmnet::cv.glmnet(x = Z, y = Y_raw, family = "mgaussian")
  fit <- glmnet::glmnet(x = Z, y = Y_raw, family = "mgaussian", lambda = cvfit$lambda.min)
  pred <- predict(fit, newx = Z)[, , 1]
  Y_resid <- scale(Y_raw - pred)
}

cat("n =", nrow(Y_raw), " p =", ncol(Y_raw), " q =", ncol(Z), "\n")
save(Y_raw, Y_resid, Z, genes, ids, file = file.path(dir_out, "gbm_clean.RData"))

## sanity check against the authors' saved workspace
cat("Z SNPs match paper:", all.equal(unname(Z[, 1:118]), unname(ref$z[, 1:118])), "\n")
cat("Z age/gender match paper:", all.equal(unname(Z[, 119:120]), unname(ref$z[, 119:120])), "\n")
if (!is.null(Y_resid)) cat("Y_resid max abs diff vs paper:", max(abs(unname(Y_resid) - unname(ref$dat))), "\n")
