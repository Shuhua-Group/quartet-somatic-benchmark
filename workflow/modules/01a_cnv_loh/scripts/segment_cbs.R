#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(DNAcopy))
args=commandArgs(trailingOnly=TRUE)
if(length(args)!=3) stop("usage: segment_cbs.R depth.tsv.gz baf.tsv.gz output_prefix")
depth=args[1]; baf=args[2]; out=args[3]
d=read.table(gzfile(depth),header=TRUE,sep='\t',check.names=FALSE)
b=read.table(gzfile(baf),header=TRUE,sep='\t',check.names=FALSE)
cbs=function(v,chr,pos){
 ok=is.finite(v) & is.finite(pos) & !is.na(chr)
 if(sum(ok)<5) stop("fewer than five finite observations available for CBS")
 x=CNA(v[ok],chr[ok],pos[ok],data.type='logratio'); x=smooth.CNA(x)
 segment(x,alpha=0.01,min.width=5,undo.splits='sdundo',undo.SD=2,verbose=0)$output
}
ds=cbs(d$LCL5_log2_self,d$chrom,(d$start+d$end)/2); write.table(ds,paste0(out,'.depth.cbs.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
if(nrow(b)>0){ bs=cbs(b$baf_dev,b$chrom,b$pos); write.table(bs,paste0(out,'.baf.cbs.tsv'),sep='\t',quote=FALSE,row.names=FALSE) }
