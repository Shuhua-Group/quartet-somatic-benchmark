suppressPackageStartupMessages(library(glmmTMB))
args<-commandArgs(trailingOnly=TRUE);if(length(args)!=3)stop("usage: run_glmm_b.R input_dir output_dir ncores")
inp<-args[1];out<-args[2];ncores<-as.integer(args[3]);dir.create(out,recursive=TRUE,showWarnings=FALSE)
full<-cbind(alt_count,ref_count)~platform*lane+target+(1|variant_id)+(1|molecular_unit)
variant<-cbind(alt_count,ref_count)~platform*lane+target+(1|variant_id)
bfgs<-glmmTMBControl(optimizer=optim,optArgs=list(method="BFGS"),parallel=ncores)
default_control<-glmmTMBControl(parallel=ncores)

runfit<-function(d,label,formula,control){
  warnings<-character();fit<-NULL;err<-"";elapsed<-system.time({
    fit<-tryCatch(withCallingHandlers(glmmTMB(formula,data=d,family=betabinomial(link="logit"),control=control),warning=function(w){warnings<<-c(warnings,conditionMessage(w));invokeRestart("muffleWarning")}),error=function(e){err<<-conditionMessage(e);NULL})
  })[["elapsed"]]
  if(is.null(fit)){
    status<-data.frame(model=label,fit_created=FALSE,pdHess=FALSE,optimizer_code=NA,optimizer_message=err,finite_fixef=FALSE,finite_positive_standard_errors=FALSE,finite_vcov=FALSE,valid_discrete_logLik=FALSE,elapsed_seconds=elapsed,gate="FAIL")
  }else{
    code<-fit$fit$convergence;msg<-if(is.null(fit$fit$message))"" else as.character(fit$fit$message)
    pd<-isTRUE(fit$sdr$pdHess);sm<-suppressWarnings(summary(fit));fx<-fixef(fit)$cond
    se<-sm$coefficients$cond[,"Std. Error"];vv<-tryCatch(as.matrix(vcov(fit)$cond),error=function(e)matrix(NA_real_,1,1));ll<-tryCatch(as.numeric(logLik(fit)),error=function(e)NA_real_)
    finite<-all(is.finite(fx));finite_se<-all(is.finite(se))&&all(se>0);finite_vcov<-all(is.finite(vv));valid_loglik<-is.finite(ll)&&ll<=0
    gate<-if(pd&&identical(as.integer(code),0L)&&finite&&finite_se&&finite_vcov&&valid_loglik)"PASS" else "FAIL"
    status<-data.frame(model=label,fit_created=TRUE,pdHess=pd,optimizer_code=code,optimizer_message=msg,finite_fixef=finite,finite_positive_standard_errors=finite_se,finite_vcov=finite_vcov,valid_discrete_logLik=valid_loglik,elapsed_seconds=elapsed,gate=gate)
    saveRDS(fit,file.path(out,paste0(label,".rds")))
    write.table(data.frame(term=names(fx),estimate=unname(fx)),file.path(out,paste0(label,".coefficients.tsv")),sep="\t",row.names=FALSE,quote=FALSE)
    writeLines(capture.output(sm),file.path(out,paste0(label,".summary.txt")))
    writeLines(capture.output(VarCorr(fit)),file.path(out,paste0(label,".variance_components.txt")))
  }
  writeLines(unique(warnings),file.path(out,paste0(label,".warnings.txt")))
  write.table(status,file.path(out,paste0(label,".convergence.tsv")),sep="\t",row.names=FALSE,quote=FALSE)
  status
}

allstatus<-list()
for(subset in c("primary_membership_1558","primary_scoring_1192")){
  d<-read.delim(gzfile(file.path(inp,paste0(subset,".glmm_b.tsv.gz"))),stringsAsFactors=FALSE)
  d$platform<-factor(d$platform,levels=c("NGS","HIFI"));d$lane<-factor(d$lane,levels=c("linear","pangenome_cpc1hprc1"));d$target<-factor(d$target,levels=c("LCL6","LCL5"))
  if(any(table(d$platform)==0)||any(table(d$lane)==0)||any(table(d$target)==0))stop("empty GLMM factor level")
  allstatus[[length(allstatus)+1]]<-runfit(d,paste0(subset,".full_default"),full,default_control)
  allstatus[[length(allstatus)+1]]<-runfit(d,paste0(subset,".full_BFGS"),full,bfgs)
  allstatus[[length(allstatus)+1]]<-runfit(d,paste0(subset,".variant_only_BFGS"),variant,bfgs)
}
st<-do.call(rbind,allstatus);write.table(st,file.path(out,"model_gate_summary.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
writeLines(capture.output(sessionInfo()),file.path(out,"sessionInfo.txt"))
writeLines(c("status\tGLMM_B_ALL_PRESPECIFIED_FITS_ATTEMPTED","interpretation\tONLY_GATE_PASS_MODELS_MAY_BE_INTERPRETED","optimizer_search\tDEFAULT_AND_BFGS_ONLY","extensions\tEXCLUDED_TO_AVOID_REFERENCE_OUTCOME_CONDITIONING",paste0("ncores\t",ncores)),file.path(out,"STATUS.tsv"))
cat("GLMM_B=ANALYSIS_COMPLETE fits=",nrow(st)," pass=",sum(st$gate=="PASS")," fail=",sum(st$gate=="FAIL"),"\n",sep="")
