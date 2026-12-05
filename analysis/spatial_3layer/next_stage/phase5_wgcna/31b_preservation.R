# Module preservation: training metacells vs each independent heldout or compartment.
suppressPackageStartupMessages(library(WGCNA))
# Use WGCNA's native parallel backend for the same official permutation calculation.
enableWGCNAThreads()
a<-commandArgs(TRUE);stopifnot(length(a)>=3)
root<-a[1];net<-a[2];out<-a[3]
other<-if(length(a)>=4) a[4] else root
dir.create(out,recursive=TRUE,showWarnings=FALSE)
ref<-as.matrix(read.csv(file.path(net,"training_logexpr.local.csv"),row.names=1,check.names=FALSE))
x<-as.matrix(read.csv(gzfile(file.path(other,"metacell_logexpr.local.csv.gz")),row.names=1,check.names=FALSE))
m<-read.csv(file.path(other,"metacell_metadata.local.csv"),stringsAsFactors=FALSE)
d<-read.csv(file.path(net,"network_design.csv"),stringsAsFactors=FALSE)
mem<-read.csv(file.path(net,"membership.csv"),stringsAsFactors=FALSE)
cols<-setNames(labels2colors(mem$module),mem$gene)
g<-intersect(colnames(ref),colnames(x))
if(length(g)!=ncol(ref))stop("missing training genes")
x<-x[,g,drop=FALSE];ref<-ref[,g,drop=FALSE]
# Main independent-patient check; optional alternative compartment requires same heldout membership.
m<-m[match(rownames(x),m$metacell),]
i<-which(m$section_id==d$holdout)
if(length(i)<30)stop("BLOCKED: heldout fewer than 30 metacells")
x<-x[i,,drop=FALSE]
if(tolower(as.character(d$patient_centered))=="true")x<-sweep(x,2,colMeans(x),"-")
ok<-apply(x,2,sd)>1e-8 & apply(ref,2,sd)>1e-8
x<-x[,ok,drop=FALSE];ref<-ref[,ok,drop=FALSE]
# Retain the full training-selected universe and grey background for the permutation null.
module_ids<-unique(mem$module[!is.na(mem$module)&mem$module!=0])
if(!length(module_ids)){
  write.csv(data.frame(status="no_non_grey_modules",holdout=d$holdout,permutations=200),file.path(out,"preservation_qc.csv"),row.names=FALSE)
  quit(save="no",status=0)
}
cols<-cols[colnames(ref)]
set.seed(d$seed)
multi<-list(training=list(data=ref),heldout=list(data=x))
mp<-modulePreservation(multi,list(training=cols),dataIsExpr=TRUE,referenceNetworks=1,nPermutations=200,networkType="signed",corFnc="bicor",corOptions="use='p', maxPOutliers=0.1",randomSeed=d$seed,verbose=3,parallelCalculation=TRUE,savePermutedStatistics=FALSE,plotInterpolation=FALSE)
z<-mp$preservation$Z[[1]][[2]]
o<-mp$preservation$observed[[1]][[2]]
write.csv(z,file.path(out,"preservation_Z.csv"));write.csv(o,file.path(out,"preservation_observed.csv"))
write.csv(data.frame(status="ok",holdout=d$holdout,n_reference=nrow(ref),n_test=nrow(x),genes=ncol(ref),non_grey_modules=length(module_ids),permutations=200,input="expression"),file.path(out,"preservation_qc.csv"),row.names=FALSE)
