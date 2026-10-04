#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(glmmTMB))
args <- commandArgs(trailingOnly=TRUE); input<-args[1]; out<-args[2]
dir.create(out,recursive=TRUE,showWarnings=FALSE)
sink(file.path(out,"sessionInfo.txt")); print(sessionInfo()); sink()
d<-read.delim(gzfile(input),stringsAsFactors=FALSE,check.names=FALSE)
req<-c("variant_id","target","platform","lane","molecular_unit","alt_count","ref_count","counter_status","vaf_pair_eligible","copy_state")
miss<-setdiff(req,names(d)); if(length(miss)) stop(paste("missing",paste(miss,collapse=",")))
d<-d[d$target=="LCL5" & d$counter_status=="OK" & d$vaf_pair_eligible==1 & d$copy_state=="COPY_NEUTRAL_NO_LOH",]
d$alt_count<-as.integer(d$alt_count); d$ref_count<-as.integer(d$ref_count); d<-d[(d$alt_count+d$ref_count)>0,]
for(x in c("variant_id","platform","lane","molecular_unit")) d[[x]]<-droplevels(factor(d[[x]]))
if(nrow(d)<100 || nlevels(d$variant_id)<20 || nlevels(d$platform)!=2 || nlevels(d$lane)!=2) stop("copy-neutral subset insufficient")
if("NGS" %in% levels(d$platform)) d$platform<-relevel(d$platform,"NGS")
if("linear_GRCh38" %in% levels(d$lane)) d$lane<-relevel(d$lane,"linear_GRCh38")
write.table(data.frame(metric=c("observations","variants","molecular_units","platform_levels","lane_levels"),value=c(nrow(d),nlevels(d$variant_id),nlevels(d$molecular_unit),nlevels(d$platform),nlevels(d$lane))),file.path(out,"copy_neutral_counts.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
full<-cbind(alt_count,ref_count)~platform*lane+(1|variant_id)+(1|molecular_unit)
variant<-cbind(alt_count,ref_count)~platform*lane+(1|variant_id)
runfit<-function(name,formula,control=NULL){
 warnings<-character(); start<-proc.time()[[3]]; fit<-NULL; err<-""
 fit_call <- function(){
  if(is.null(control)) glmmTMB(formula,family=betabinomial(link="logit"),data=d)
  else glmmTMB(formula,family=betabinomial(link="logit"),data=d,control=control)
 }
 tryCatch(withCallingHandlers({fit <- fit_call()},warning=function(w){warnings<<-c(warnings,conditionMessage(w));invokeRestart("muffleWarning")}),error=function(e){err<<-conditionMessage(e)})
 elapsed<-proc.time()[[3]]-start; created<-!is.null(fit); pd<-created && isTRUE(fit$sdr$pdHess); code<-if(created) fit$fit$convergence else NA_integer_; msg<-if(created && !is.null(fit$fit$message)) fit$fit$message else err
 finite_fixef<-FALSE; finite_positive_se<-FALSE; finite_vcov<-FALSE; valid_loglik<-FALSE
 if(created){
  sm<-suppressWarnings(summary(fit)); fx<-fixef(fit)$cond; se<-sm$coefficients$cond[,"Std. Error"]
  vv<-tryCatch(as.matrix(vcov(fit)$cond),error=function(e)matrix(NA_real_,1,1)); ll<-tryCatch(as.numeric(logLik(fit)),error=function(e)NA_real_)
  finite_fixef<-all(is.finite(fx)); finite_positive_se<-all(is.finite(se))&&all(se>0); finite_vcov<-all(is.finite(vv)); valid_loglik<-is.finite(ll)&&ll<=0
 }
 gate<-created && pd && identical(as.integer(code),0L) && finite_fixef && finite_positive_se && finite_vcov && valid_loglik
 writeLines(deparse(formula),file.path(out,paste0(name,".formula.txt"))); writeLines(unique(warnings),file.path(out,paste0(name,".warnings.txt")))
 write.table(data.frame(fit_created=created,pdHess=pd,optimizer_code=code,optimizer_message=msg,finite_fixef=finite_fixef,finite_positive_standard_errors=finite_positive_se,finite_vcov=finite_vcov,valid_discrete_logLik=valid_loglik,elapsed_seconds=elapsed,gate=ifelse(gate,"PASS","FAIL")),file.path(out,paste0(name,".convergence.tsv")),sep="\t",quote=FALSE,row.names=FALSE)
 if(created){saveRDS(fit,file.path(out,paste0(name,".rds"))); capture.output(summary(fit),file=file.path(out,paste0(name,".summary.txt"))); capture.output(VarCorr(fit),file=file.path(out,paste0(name,".variance_components.txt"))); co<-as.data.frame(summary(fit)$coefficients$cond);co$term<-rownames(co);rownames(co)<-NULL;co$odds_ratio<-exp(co$Estimate);co$ci95_low<-exp(co$Estimate-1.96*co$`Std. Error`);co$ci95_high<-exp(co$Estimate+1.96*co$`Std. Error`);write.table(co,file.path(out,paste0(name,".coefficients.tsv")),sep="\t",quote=FALSE,row.names=FALSE)}
 data.frame(model=name,fit_created=created,pdHess=pd,optimizer_code=code,optimizer_message=msg,finite_fixef=finite_fixef,finite_positive_standard_errors=finite_positive_se,finite_vcov=finite_vcov,valid_discrete_logLik=valid_loglik,elapsed_seconds=elapsed,gate=ifelse(gate,"PASS","FAIL"))
}
bfgs<-glmmTMBControl(optimizer=optim,optArgs=list(method="BFGS"))
g<-rbind(runfit("copy_neutral_full_default",full),runfit("copy_neutral_full_BFGS",full,bfgs),runfit("copy_neutral_variant_only_BFGS",variant,bfgs))
write.table(g,file.path(out,"copy_neutral_model_gate_summary.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
# A failed convergence/Hessian gate is a scientific result, not a pipeline
# crash. Downstream closeout records non-estimability and prohibits coefficient
# interpretation; no additional optimizer is searched.
cat("COPY_NEUTRAL_GLMM_ATTEMPTS_COMPLETE pass=",sum(g$gate=="PASS")," fail=",sum(g$gate=="FAIL"),"\n",sep="")
