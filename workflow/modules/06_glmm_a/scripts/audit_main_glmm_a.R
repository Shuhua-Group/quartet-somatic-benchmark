#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(glmmTMB))
args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=2) stop("usage: audit_main_glmm_a.R matched_rerun_dir output_tsv")
root <- args[1]; output <- args[2]
labels <- c("full_default","full_BFGS","variant_only_BFGS")
all_rds <- list.files(root,pattern="\\.rds$",recursive=TRUE,full.names=TRUE)

audit_one <- function(label){
  hits <- all_rds[basename(all_rds)==paste0(label,".rds")]
  if(length(hits)!=1) stop(paste("expected exactly one RDS for",label,"found",length(hits)))
  fit <- readRDS(hits[1]); code <- as.integer(fit$fit$convergence); pd <- isTRUE(fit$sdr$pdHess)
  sm <- suppressWarnings(summary(fit)); fx <- fixef(fit)$cond; se <- sm$coefficients$cond[,"Std. Error"]
  vv <- tryCatch(as.matrix(vcov(fit)$cond),error=function(e)matrix(NA_real_,1,1))
  ll <- tryCatch(as.numeric(logLik(fit)),error=function(e)NA_real_)
  finite_fixef <- all(is.finite(fx)); finite_se <- all(is.finite(se))&&all(se>0)
  finite_vcov <- all(is.finite(vv)); valid_loglik <- is.finite(ll)&&ll<=0
  pass <- identical(code,0L)&&pd&&finite_fixef&&finite_se&&finite_vcov&&valid_loglik
  data.frame(model=label,rds=hits[1],optimizer_code=code,pdHess=pd,
    finite_fixef=finite_fixef,finite_positive_standard_errors=finite_se,
    finite_vcov=finite_vcov,logLik=ll,valid_discrete_logLik=valid_loglik,
    corrected_gate=if(pass)"PASS" else "FAIL",stringsAsFactors=FALSE)
}

audit <- do.call(rbind,lapply(labels,audit_one))
expected <- c(full_default="FAIL",full_BFGS="FAIL",variant_only_BFGS="PASS")
observed <- setNames(audit$corrected_gate,audit$model)
if(!identical(observed[names(expected)],expected)) stop(paste("GLMM A corrected gate drift:",paste(names(observed),observed,collapse=",")))
write.table(audit,output,sep="\t",quote=FALSE,row.names=FALSE,na="NA")
cat("GLMM_A_CORRECTED_NUMERICAL_AUDIT=PASS full_valid=0 variant_only_valid=1\n")
