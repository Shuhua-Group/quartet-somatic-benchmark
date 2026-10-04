suppressPackageStartupMessages(library(glmmTMB))
args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 2) stop("usage: audit_glmm_b.R models_dir output_dir")
models_dir <- args[1]
out <- args[2]
dir.create(out, recursive=TRUE, showWarnings=FALSE)

files <- sort(list.files(models_dir, pattern="\\.rds$", full.names=TRUE))
if (length(files) != 6) stop(paste("expected 6 RDS files, found", length(files)))

audit_one <- function(path) {
  fit <- readRDS(path)
  model <- sub("\\.rds$", "", basename(path))
  code <- as.integer(fit$fit$convergence)
  pd <- isTRUE(fit$sdr$pdHess)
  fixed <- fixef(fit)$cond
  summary_object <- suppressWarnings(summary(fit))
  coefficients <- summary_object$coefficients$cond
  standard_errors <- coefficients[, "Std. Error"]
  covariance <- tryCatch(as.matrix(vcov(fit)$cond), error=function(e) matrix(NA_real_, 1, 1))
  likelihood <- tryCatch(as.numeric(logLik(fit)), error=function(e) NA_real_)
  dispersion <- tryCatch(as.numeric(sigma(fit)), error=function(e) NA_real_)
  finite_fixef <- all(is.finite(fixed))
  finite_positive_se <- all(is.finite(standard_errors)) && all(standard_errors > 0)
  finite_vcov <- all(is.finite(covariance))
  valid_discrete_loglik <- is.finite(likelihood) && likelihood <= 0
  corrected_pass <- identical(code, 0L) && pd && finite_fixef && finite_positive_se && finite_vcov && valid_discrete_loglik
  reasons <- character()
  if (!identical(code, 0L)) reasons <- c(reasons, "OPTIMIZER_CODE_NONZERO")
  if (!pd) reasons <- c(reasons, "NON_POSITIVE_DEFINITE_HESSIAN")
  if (!finite_fixef) reasons <- c(reasons, "NONFINITE_FIXED_EFFECT")
  if (!finite_positive_se) reasons <- c(reasons, "NONFINITE_OR_NONPOSITIVE_STANDARD_ERROR")
  if (!finite_vcov) reasons <- c(reasons, "NONFINITE_FIXED_EFFECT_COVARIANCE")
  if (!valid_discrete_loglik) reasons <- c(reasons, "INVALID_DISCRETE_LOG_LIKELIHOOD")
  data.frame(
    model=model, optimizer_code=code, pdHess=pd, finite_fixef=finite_fixef,
    finite_positive_standard_errors=finite_positive_se, finite_vcov=finite_vcov,
    logLik=likelihood, valid_discrete_logLik=valid_discrete_loglik,
    dispersion=dispersion, max_abs_fixef=max(abs(fixed)),
    corrected_gate=if (corrected_pass) "PASS" else "FAIL",
    failure_reasons=if (length(reasons)) paste(reasons, collapse=";") else "NONE",
    stringsAsFactors=FALSE
  )
}

audit <- do.call(rbind, lapply(files, audit_one))
if (nrow(audit) != 6 || sum(audit$corrected_gate == "PASS") != 0) {
  stop(paste("corrected GLMM B gate contract changed: pass=", sum(audit$corrected_gate == "PASS")))
}
write.table(audit, file.path(out, "corrected_model_gate_summary.tsv"), sep="\t", row.names=FALSE, quote=FALSE, na="NA")
writeLines(c(
  "status\tGLMM_B_NUMERICAL_AUDIT_COMPLETE",
  "prespecified_fits\t6",
  "inferentially_valid_fits\t0",
  "coefficient_interpretation\tPROHIBITED",
  "optimizer_search\tNO_ADDITIONAL_OPTIMIZERS",
  "resolution\tPAIRED_TECHNICAL_MOLECULAR_UNIT_EXACT_ANALYSIS"
), file.path(out, "GLMM_B_STATUS.tsv"))
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
cat("GLMM_B_NUMERICAL_AUDIT=PASS valid=0 invalid=6\n")
