# Native WGCNA on patient-balanced metacells; training-only gene and power selection.
suppressPackageStartupMessages(library(WGCNA))
# --- Parse inputs and load the private metacell matrix ---
a<-commandArgs(TRUE);stopifnot(length(a)>=3)
root<-a[1];out<-a[2];action<-a[3];center<-if(length(a)>=4) a[4]!="uncentered" else TRUE
stopifnot(action%in%c("diagnose","fit"))
dir.create(out,recursive=TRUE,showWarnings=FALSE)
if(file.exists(file.path(out,"loadings.csv")))stop("network output already exists")
x<-as.matrix(read.csv(gzfile(file.path(root,"metacell_logexpr.local.csv.gz")),row.names=1,check.names=FALSE))
md<-read.csv(file.path(root,"metacell_metadata.local.csv"),stringsAsFactors=FALSE)
stopifnot(!anyDuplicated(md$metacell),all(rownames(x)%in%md$metacell),all(is.finite(x)))
md<-md[match(rownames(x),md$metacell),]
ds<-read.csv(file.path(root,"design.csv"),stringsAsFactors=FALSE)
# --- Balance training patients and apply the selected centering mode ---
set.seed(ds$seed)
ids<-split(which(md$role=="train"),md$section_id[md$role=="train"])
ids<-ids[lengths(ids)>=30]
if(length(ids)<3)stop("BLOCKED: fewer than 3 supported training patients")
n<-min(lengths(ids)); sel<-unlist(lapply(ids,function(v)sample(v,n)))
train<-x[sel,,drop=FALSE];meta<-md[sel,]
z<-train
if(center)for(s in unique(meta$section_id)){
  i<-which(meta$section_id==s);z[i,]<-sweep(z[i,,drop=FALSE],2,colMeans(z[i,,drop=FALSE]),"-")
}
gsg<-goodSamplesGenes(z,verbose=0)
if(!all(gsg$goodSamples))stop("bad training metacells; audit before proceeding")
z<-z[,gsg$goodGenes,drop=FALSE]
sd<-apply(z,2,sd);keep<-is.finite(sd)&sd>1e-8
z<-z[,keep,drop=FALSE];sd<-sd[keep]
projection_center<-colMeans(z)
if(ncol(z)<100)stop("too few training genes")
# --- Diagnose and select a soft-threshold using training data only ---
# WGCNA power candidates follow PHASE5_TASKS; inspect scale-free fit and mean connectivity on training only.
sft<-pickSoftThreshold(z,powerVector=c(1:10,seq(12,20,2)),networkType="signed",corFnc="bicor",corOptions=list(use="p",maxPOutliers=.1),verbose=0)
write.csv(sft$fitIndices,file.path(out,"soft_threshold.csv"),row.names=FALSE)
write.csv(meta[,c("metacell","section_id")],file.path(out,"training_metacells.local.csv"),row.names=FALSE)
if(action=="diagnose")quit(save="no")
stopifnot(action=="fit")
# Select the best training-only fit among negative-slope candidates whose mean degree is at least one.
# Mean connectivity is the average number of weighted links per gene; below one the network is nearly empty.
fit<-sft$fitIndices
ok<-is.finite(fit$SFT.R.sq)&is.finite(fit$slope)&is.finite(fit$mean.k.)&fit$slope<0&fit$mean.k.>=1
if(!any(ok))stop("BLOCKED: no candidate has a negative scale-free slope and mean connectivity >= 1")
eligible<-which(ok);best<-eligible[which.max(fit$SFT.R.sq[eligible])]
power<-as.numeric(fit$Power[best]);selection<-"max_training_R2_negative_slope_meanK_ge_1"
write.csv(data.frame(power=power,selection=selection,min_mean_k=1),file.path(out,"selected_power.csv"),row.names=FALSE)
# --- Discover signed modules and calculate fixed training loadings ---
net<-blockwiseModules(z,power=power,networkType="signed",TOMType="signed",corType="bicor",maxPOutliers=.1,minModuleSize=30,mergeCutHeight=.25,numericLabels=TRUE,maxBlockSize=5000,randomSeed=ds$seed,verbose=2)
modules<-setNames(net$colors,colnames(z))
load<-list();hubs<-list()
for(k in sort(setdiff(unique(modules),0))){
  genes<-names(modules)[modules==k]
  a0<-scale(z[,genes,drop=FALSE],center=TRUE,scale=sd[genes])
  pc<-prcomp(a0,center=FALSE,scale.=FALSE,rank.=1)
  w<-pc$rotation[,1];eig<-as.numeric(a0%*%w)
  if(cor(eig,rowMeans(a0))<0){w<--w;eig<--eig}
  id<-paste0("M",k)
  kme<-as.numeric(bicor(z[,genes,drop=FALSE],eig,maxPOutliers=.1))
  adj<-adjacency(z[,genes,drop=FALSE],type="signed",power=power,corFnc="bicor",corOptions=list(use="p",maxPOutliers=.1))
  # Save the PCA center after the same patient-centering transformation used for training.
  load[[id]]<-data.frame(module=id,gene=genes,mean=projection_center[genes],sd=sd[genes],loading=w)
  hubs[[id]]<-data.frame(module=id,gene=genes,kME=kme,kWithin=rowSums(adj)-diag(adj))
}
# Save the complete training result even when every gene is grey; downstream module tests then report BLOCKED.
# --- Export module membership, hubs, design, and runtime provenance ---
if(!length(load)){
  write.csv(data.frame(module=character(),gene=character(),mean=numeric(),sd=numeric(),loading=numeric()),file.path(out,"loadings.csv"),row.names=FALSE)
  write.csv(data.frame(module=character(),gene=character(),kME=numeric(),kWithin=numeric()),file.path(out,"hubs.csv"),row.names=FALSE)
  write.csv(data.frame(status="no_non_grey_modules",n_modules=0,n_grey=sum(modules==0)),file.path(out,"module_status.csv"),row.names=FALSE)
}else{
  write.csv(do.call(rbind,load),file.path(out,"loadings.csv"),row.names=FALSE)
  write.csv(do.call(rbind,hubs),file.path(out,"hubs.csv"),row.names=FALSE)
  write.csv(data.frame(status="ok",n_modules=length(load),n_grey=sum(modules==0)),file.path(out,"module_status.csv"),row.names=FALSE)
}
write.csv(data.frame(gene=names(modules),module=modules),file.path(out,"membership.csv"),row.names=FALSE)
write.csv(data.frame(ds,power=power,power_selection=selection,patient_centered=center,n_train=nrow(z),n_per_patient=n),file.path(out,"network_design.csv"),row.names=FALSE)
write.csv(z,file.path(out,"training_logexpr.local.csv"),row.names=TRUE)
writeLines(capture.output(sessionInfo()),file.path(out,"session.txt"))
