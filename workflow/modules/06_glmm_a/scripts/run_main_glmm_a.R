#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(glmmTMB))
args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 3) stop("usage: run_main_glmm_a.R input.tsv.gz outdir ncores")
input <- args[1]; out <- args[2]; ncores <- as.integer(args[3])
dir.create(out, recursive=TRUE, showWarnings=FALSE)
d <- read.delim(gzfile(input), stringsAsFactors=FALSE, check.names=FALSE)
required <- c("variant_id","target","platform","lane","molecular_unit","alt_count","ref_count","counter_status","vaf_pair_eligible")
missing <- setdiff(required,names(d)); if(length(missing)) stop(paste("missing",paste(missing,collapse=",")))
d <- d[d$target=="LCL5" & d$counter_status=="OK" & d$vaf_pair_eligible==1,]
d$alt_count <- as.integer(d$alt_count); d$ref_count <- as.integer(d$ref_count)
d <- d[(d$alt_count+d$ref_count)>0,]
for(x in c("variant_id","platform","lane","molecular_unit")) d[[x]] <- droplevels(factor(d[[x]]))
if(nlevels(d$platform)!=2 || nlevels(d$lane)!=2) stop("both platforms and lanes required")
if("NGS" %in% levels(d$platform)) d$platform <- relevel(d$platform,"NGS")
if("linear" %in% levels(d$lane)) d$lane <- relevel(d$lane,"linear")

full <- cbind(alt_count,ref_count)~platform*lane+(1|variant_id)+(1|molecular_unit)
variant <- cbind(alt_count,ref_count)~platform*lane+(1|variant_id)
default_control <- glmmTMBControl(parallel=ncores)
bfgs <- glmmTMBControl(optimizer=optim,optArgs=list(method="BFGS"),parallel=ncores)

runfit <- function(label,formula,control) {
  warnings <- character(); fit <- NULL; error <- ""
  elapsed <- system.time({fit <- tryCatch(withCallingHandlers(
    glmmTMB(formula,data=d,family=betabinomial(link="logit"),control=control),
    warning=function(w){warnings <<- c(warnings,conditionMessage(w));invokeRestart("muffleWarning")}),
    error=function(e){error <<- conditionMessage(e);NULL})})[["elapsed"]]
  if(is.null(fit)) {
    status <- data.frame(fit_created=FALSE,pdHess=FALSE,optimizer_code=NA,optimizer_message=error,finite_fixef=FALSE,finite_positive_standard_errors=FALSE,finite_vcov=FALSE,valid_discrete_logLik=FALSE,elapsed_seconds=elapsed,gate="FAIL")
  } else {
    code <- fit$fit$convergence; message <- if(is.null(fit$fit$message)) "" else as.character(fit$fit$message)
    pd <- isTRUE(fit$sdr$pdHess); sm <- suppressWarnings(summary(fit)); fx <- fixef(fit)$cond
    se <- sm$coefficients$cond[,"Std. Error"]
    vv <- tryCatch(as.matrix(vcov(fit)$cond),error=function(e)matrix(NA_real_,1,1))
    ll <- tryCatch(as.numeric(logLik(fit)),error=function(e)NA_real_)
    finite_fixef <- all(is.finite(fx)); finite_positive_se <- all(is.finite(se)) && all(se>0)
    finite_vcov <- all(is.finite(vv)); valid_loglik <- is.finite(ll) && ll<=0
    gate <- pd && identical(as.integer(code),0L) && finite_fixef && finite_positive_se && finite_vcov && valid_loglik
    status <- data.frame(fit_created=TRUE,pdHess=pd,optimizer_code=code,optimizer_message=message,finite_fixef=finite_fixef,finite_positive_standard_errors=finite_positive_se,finite_vcov=finite_vcov,valid_discrete_logLik=valid_loglik,elapsed_seconds=elapsed,gate=ifelse(gate,"PASS","FAIL"))
    saveRDS(fit,file.path(out,paste0(label,".rds")))
    co <- as.data.frame(sm$coefficients$cond); co$term <- rownames(co); rownames(co) <- NULL
    co$odds_ratio <- exp(co$Estimate); co$ci95_low <- exp(co$Estimate-1.96*co$`Std. Error`); co$ci95_high <- exp(co$Estimate+1.96*co$`Std. Error`)
    write.table(co,file.path(out,paste0(label,".coefficients.tsv")),sep="\t",quote=FALSE,row.names=FALSE)
    writeLines(capture.output(summary(fit)),file.path(out,paste0(label,".summary.txt")))
    writeLines(capture.output(VarCorr(fit)),file.path(out,paste0(label,".variance_components.txt")))
  }
  writeLines(unique(warnings),file.path(out,paste0(label,".warnings.txt")))
  write.table(status,file.path(out,paste0(label,".convergence.tsv")),sep="\t",quote=FALSE,row.names=FALSE)
  cbind(model=label,status)
}
status <- rbind(
  runfit("full_default",full,default_control),
  runfit("full_BFGS",full,bfgs),
  runfit("variant_only_BFGS",variant,bfgs))
write.table(status,file.path(out,"model_gate_summary.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
write.table(data.frame(metric=c("observations","variants","molecular_units","platform_levels","lane_levels"),value=c(nrow(d),nlevels(d$variant_id),nlevels(d$molecular_unit),nlevels(d$platform),nlevels(d$lane))),file.path(out,"result_summary.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(out,"sessionInfo.txt"))
cat("GLMM_A_MAIN_ATTEMPTS_COMPLETE pass=",sum(status$gate=="PASS")," fail=",sum(status$gate=="FAIL"),"\n",sep="")
