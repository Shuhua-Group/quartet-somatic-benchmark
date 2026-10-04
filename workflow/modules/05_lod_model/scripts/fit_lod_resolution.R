args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 5) {
  stop("usage: fit_lod_resolution.R input.tsv.gz output_dir bootstraps ncores min_valid_fraction")
}
input <- args[1]
out <- args[2]
B <- as.integer(args[3])
ncores <- as.integer(args[4])
min_valid_fraction <- as.numeric(args[5])
stopifnot(B >= 1000L, ncores >= 4L, min_valid_fraction == 0.80)
dir.create(out, recursive=TRUE, showWarnings=FALSE)

d <- read.delim(gzfile(input), check.names=FALSE, stringsAsFactors=FALSE)
stopifnot(nrow(d) == 1192L * 17L, length(unique(d$variant_id)) == 1192L)
d$detected <- as.integer(d$exact_pass_detected)
d$canonical_vaf <- as.numeric(d$canonical_vaf)
d$logit_vaf <- qlogis(pmin(pmax(d$canonical_vaf, 1e-6), 1-1e-6))

wilson <- function(x, n, z=1.959963984540054) {
  if (n == 0) return(c(NA_real_, NA_real_))
  p <- x/n
  den <- 1+z*z/n
  c(
    (p+z*z/(2*n)-z*sqrt(p*(1-p)/n+z*z/(4*n*n)))/den,
    (p+z*z/(2*n)+z*sqrt(p*(1-p)/n+z*z/(4*n*n)))/den
  )
}

seed_summary <- do.call(rbind, lapply(
  split(d, list(d$platform, d$target_depth, d$seed), drop=TRUE),
  function(x) {
    ci <- wilson(sum(x$detected), nrow(x))
    data.frame(
      platform=x$platform[1], target_depth=x$target_depth[1], seed=x$seed[1],
      detected=sum(x$detected), denominator=nrow(x),
      detection_fraction=mean(x$detected), ci95_low=ci[1], ci95_high=ci[2]
    )
  }
))
write.table(seed_summary, file.path(out, "detection_by_seed.tsv"), sep="\t", row.names=FALSE, quote=FALSE)

targets <- c(0.50, 0.90, 0.95)
fit_curve <- function(x) {
  x$seed_factor <- factor(x$seed)
  form <- if (nlevels(x$seed_factor) > 1) {
    detected ~ logit_vaf + seed_factor
  } else {
    detected ~ logit_vaf
  }
  f <- tryCatch(
    suppressWarnings(glm(form, data=x, family=binomial())),
    error=function(e) NULL
  )
  if (is.null(f)) return(NULL)
  cf <- coef(f)
  slope <- unname(cf["logit_vaf"])
  if (!is.finite(slope) || any(!is.finite(cf))) return(NULL)
  seeds <- levels(x$seed_factor)
  if (slope <= 0) {
    return(list(fit=f, lod=rep(NA_real_, length(targets)), slope=slope,
                seeds=seeds, monotone=FALSE))
  }
  solve_one <- function(p) {
    fn <- function(z) {
      nd <- data.frame(
        logit_vaf=rep(z, length(seeds)),
        seed_factor=factor(seeds, levels=seeds)
      )
      mean(predict(f, newdata=nd, type="response"))-p
    }
    lo <- fn(-30)
    hi <- fn(30)
    if (!is.finite(lo) || !is.finite(hi) || lo*hi > 0) return(NA_real_)
    plogis(uniroot(fn, c(-30, 30), tol=1e-10)$root)
  }
  lod <- vapply(targets, solve_one, numeric(1))
  list(fit=f, lod=lod, slope=slope, seeds=seeds,
       monotone=all(is.finite(lod)))
}

groups <- split(d, list(d$platform, d$target_depth), drop=TRUE)
allrows <- list()
coefrows <- list()
gi <- 0L
for (nm in names(groups)) {
  x <- groups[[nm]]
  gi <- gi+1L
  fo <- fit_curve(x)
  if (is.null(fo)) stop(paste("numerical point-model failure", nm))

  vids <- unique(x$variant_id)
  set.seed(20260901L+gi)
  boot <- parallel::mclapply(seq_len(B), function(i) {
    sampled <- sample(vids, length(vids), replace=TRUE)
    xb <- do.call(rbind, lapply(seq_along(sampled), function(j) {
      z <- x[x$variant_id == sampled[j], , drop=FALSE]
      z$boot_block <- j
      z
    }))
    fb <- fit_curve(xb)
    if (is.null(fb) || !isTRUE(fb$monotone)) {
      rep(NA_real_, length(targets))
    } else {
      fb$lod
    }
  }, mc.cores=ncores, mc.preschedule=TRUE)
  bm <- do.call(rbind, boot)
  valid <- apply(bm, 1, function(z) all(is.finite(z)))
  valid_fraction <- mean(valid)
  vmin <- min(x$canonical_vaf)
  vmax <- max(x$canonical_vaf)

  for (j in seq_along(targets)) {
    p <- targets[j]
    raw_est <- fo$lod[j]
    status <- if (!isTRUE(fo$monotone) || !is.finite(raw_est)) {
      "NON_ESTIMABLE_NONMONOTONE_POINT_MODEL"
    } else if (valid_fraction < min_valid_fraction) {
      "NON_ESTIMABLE_BOOTSTRAP_MONOTONICITY_BELOW_80_PERCENT"
    } else if (raw_est < vmin) {
      "NON_ESTIMABLE_EXTRAPOLATED_BELOW_OBSERVED_VAF"
    } else if (raw_est > vmax) {
      "NON_ESTIMABLE_EXTRAPOLATED_ABOVE_OBSERVED_VAF"
    } else {
      "ESTIMABLE_WITHIN_OBSERVED_VAF_RANGE"
    }
    reportable <- identical(status, "ESTIMABLE_WITHIN_OBSERVED_VAF_RANGE")
    qs <- c(NA_real_, NA_real_)
    if (reportable && any(valid)) {
      qs <- quantile(bm[valid, j], c(.025, .975), na.rm=TRUE, names=FALSE)
    }
    allrows[[length(allrows)+1L]] <- data.frame(
      platform=x$platform[1], target_depth=x$target_depth[1], probability=p,
      lod_vaf=if (reportable) raw_est else NA_real_,
      ci95_low=if (reportable) qs[1] else NA_real_,
      ci95_high=if (reportable) qs[2] else NA_real_,
      diagnostic_point_lod_vaf=raw_est,
      observed_vaf_min=vmin, observed_vaf_max=vmax,
      point_logit_vaf_slope=fo$slope,
      bootstrap_valid=sum(valid), bootstrap_total=B,
      bootstrap_valid_fraction=valid_fraction,
      estimate_status=status
    )
  }
  coefrows[[length(coefrows)+1L]] <- data.frame(
    platform=x$platform[1], target_depth=x$target_depth[1],
    intercept=unname(coef(fo$fit)[1]), logit_vaf_slope=fo$slope,
    point_monotone=isTRUE(fo$monotone), seed_levels=paste(fo$seeds, collapse=","),
    seed_adjustment=if (length(fo$seeds)>1) "FIXED_EFFECT_MARGINALIZED" else "SINGLE_FULL_DEPTH_SEED",
    n_rows=nrow(x), n_variants=length(vids), events=sum(x$detected),
    bootstrap_valid=sum(valid), bootstrap_total=B,
    bootstrap_valid_fraction=valid_fraction
  )
}

lod <- do.call(rbind, allrows)
coefs <- do.call(rbind, coefrows)
nonestimable <- lod[lod$estimate_status != "ESTIMABLE_WITHIN_OBSERVED_VAF_RANGE", ]
write.table(lod, file.path(out, "LOD50_90_95.tsv"), sep="\t", row.names=FALSE, quote=FALSE, na="NA")
write.table(nonestimable, file.path(out, "nonestimable_targets.tsv"), sep="\t", row.names=FALSE, quote=FALSE, na="NA")
write.table(coefs, file.path(out, "model_coefficients.tsv"), sep="\t", row.names=FALSE, quote=FALSE, na="NA")

n_estimable <- sum(lod$estimate_status == "ESTIMABLE_WITHIN_OBSERVED_VAF_RANGE")
n_nonestimable <- nrow(lod)-n_estimable
writeLines(c(
  "status\tFORMAL_LOD_ANALYSIS_COMPLETE_WITH_NONESTIMABLE_TARGETS",
  "primary_denominator\t1192",
  paste0("bootstrap_replicates\t", B),
  paste0("minimum_bootstrap_valid_fraction\t", format(min_valid_fraction, nsmall=2)),
  paste0("ncores\t", ncores),
  paste0("estimable_targets\t", n_estimable),
  paste0("nonestimable_targets\t", n_nonestimable),
  "uncertainty\tLOCUS_CLUSTER_BOOTSTRAP",
  "seed_handling\tFIXED_EFFECT_WITH_MARGINAL_PREDICTION_WITHIN_DOWNSAMPLED_DEPTH",
  "model\tBINOMIAL_LOGIT_DETECTION_VS_LOGIT_CANONICAL_VAF_SEPARATE_BY_PLATFORM_DEPTH",
  "nonestimable_policy\tNA_IF_BOOTSTRAP_VALIDITY_BELOW_80_PERCENT_OR_POINT_ESTIMATE_OUTSIDE_OBSERVED_VAF_RANGE",
  "scientific_claim\tNONESTIMABLE_IS_NOT_ZERO_AND_NOT_A_FAILED_DETECTION_RATE"
), file.path(out, "STATUS.tsv"))
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
cat("FORMAL_LOD_RESOLUTION=PASS primary=1192 estimable=", n_estimable,
    " nonestimable=", n_nonestimable, " bootstraps=", B, "\n", sep="")
