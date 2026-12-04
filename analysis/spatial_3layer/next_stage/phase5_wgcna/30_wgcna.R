# Native WGCNA on patient-balanced metacells; training-only gene and power selection.
suppressPackageStartupMessages(library(WGCNA))
a<-commandArgs(TRUE);stopifnot(length(a)>=3)
root<-a[1];out<-a[2];action<-a[3];center<-if(length(a)>=5) a[5]!="uncentered" else TRUE
stopifnot(action%in%c("diagnose","fit"))
dir.create(out,recursive=TRUE,showWarnings=FALSE)
if(file.exists(file.path(out,"loadings.csv")))stop("network output already exists")
x<-as.matrix(read.csv(gzfile(file.path(root,"metacell_logexpr.local.csv.gz")),row.names=1,check.names=FALSE))
md<-read.csv(file.path(root,"metacell_metadata.local.csv"),stringsAsFactors=FALSE)
stopifnot(!anyDuplicated(md$metacell),all(rownames(x)%in%md$metacell),all(is.finite(x)))
md<-md[match(rownames(x),md$metacell),]
ds<-read.csv(file.path(root,"design.csv"),stringsAsFactors=FALSE)
set.seed(ds$seed)
ids<-split(which(md$role=="train"),md$section_id[md$role=="train"])
ids<-ids[lengths(ids)>=30]
if(length(ids)<3)stop("BLOCKED: fewer than 3 supported training patients")
n<-min(lengths(ids)); sel<-unlist(lapply(ids,function(v)sample(v,n)))
train<-x[sel,,drop=FALSE];meta<-md[sel,]
mu<-colMeans(train)
z<-train
if(center)for(s in unique(meta$section_id)){
  i<-which(meta$section_id==s);z[i,]<-sweep(z[i,,drop=FALSE],2,colMeans(z[i,,drop=FALSE]),"-")
}
gsg<-goodSamplesGenes(z,verbose=0)
if(!all(gsg$goodSamples))stop("bad training metacells; audit before proceeding")
z<-z[,gsg$goodGenes,drop=FALSE]
sd<-apply(z,2,sd);keep<-is.finite(sd)&sd>1e-8
z<-z[,keep,drop=FALSE];sd<-sd[keep];mu<-mu[colnames(z)]
if(ncol(z)<100)stop("too few training genes")
sft<-pickSoftThreshold(z,powerVector=c(1:10,seq(12,20,2)),networkType="signed",corFnc="bicor",corOptions=list(use="p",maxPOutliers=.1),verbose=0)
write.csv(sft$fitIndices,file.path(out,"soft_threshold.csv"),row.names=FALSE)
write.csv(meta[,c("metacell","section_id")],file.path(out,"training_metacells.local.csv"),row.names=FALSE)
if(action=="diagnose")quit(save="no")
stopifnot(length(a)>=4)
power<-as.numeric(a[4]);stopifnot(is.finite(power),power>0)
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
  load[[id]]<-data.frame(module=id,gene=genes,mean=mu[genes],sd=sd[genes],loading=w)
  hubs[[id]]<-data.frame(module=id,gene=genes,kME=kme,kWithin=rowSums(adj)-diag(adj))
}
if(!length(load))stop("BLOCKED: no non-grey modules")
write.csv(do.call(rbind,load),file.path(out,"loadings.csv"),row.names=FALSE)
write.csv(do.call(rbind,hubs),file.path(out,"hubs.csv"),row.names=FALSE)
write.csv(data.frame(gene=names(modules),module=modules),file.path(out,"membership.csv"),row.names=FALSE)
write.csv(data.frame(ds,power=power,patient_centered=center,n_train=nrow(z),n_per_patient=n),file.path(out,"network_design.csv"),row.names=FALSE)
write.csv(z,file.path(out,"training_logexpr.local.csv"),row.names=TRUE)
writeLines(capture.output(sessionInfo()),file.path(out,"session.txt"))
