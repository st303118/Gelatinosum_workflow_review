args<-commandArgs(trailingOnly=TRUE);stopifnot(length(args)==1)
suppressPackageStartupMessages(library(DESeq2));suppressPackageStartupMessages(library(jsonlite))
p<-read_json(args[1],simplifyVector=TRUE);models<-p$sibling_models
models<-rbind(models,data.frame(name='diatom',path=file.path(p$run,'diatom/results/DESeq2_fitted_model.rds'),stringsAsFactors=FALSE))
out<-list()
for(i in seq_len(nrow(models))){
 d<-readRDS(models$path[i]);stopifnot(ncol(d)==12,all(colnames(d)==p$sample_order))
 X<-model.matrix(design(d),as.data.frame(colData(d)));cut<-qf(.99,ncol(X),ncol(d)-ncol(X));mc<-as.data.frame(mcols(d))
 cooks<-assays(d)[['cooks']];maxc<-if('maxCooks'%in%names(mc))mc$maxCooks else apply(cooks,1,max,na.rm=TRUE)
 finite_disp<-sum(is.finite(dispersions(d))&dispersions(d)>0)
 stopifnot(finite_disp==nrow(d))
 out[[models$name[i]]]<-list(fitted_transcripts=nrow(d),dispersion_fit=attr(dispersionFunction(d),'fitType'),
   finite_positive_dispersions=finite_disp,beta_converged=if('betaConv'%in%names(mc))sum(mc$betaConv,na.rm=TRUE) else NULL,
   beta_nonconverged=if('betaConv'%in%names(mc))sum(!mc$betaConv,na.rm=TRUE) else NULL,
   native_Cooks_cutoff=cut,transcripts_over_native_Cooks_cutoff=sum(maxc>cut,na.rm=TRUE),
   sample_transcripts_over_Cooks_cutoff=as.list(setNames(colSums(cooks>cut,na.rm=TRUE),colnames(d))),
   all_original_samples_retained=TRUE,model_refitted=FALSE)
}
write_json(list(status='complete_read_only_model_QA',models=out,scope='Influence and convergence review of completed non-Rhodophyta models only'),
 file.path(p$run,'diatom/results/model_review_all_three.json'),auto_unbox=TRUE,pretty=TRUE,digits=17)
