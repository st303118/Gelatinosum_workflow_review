contrasts_fixed<-list(H_vs_M=c('H','M'),L_vs_M=c('L','M'),H_vs_L=c('H','L'))
write_tsv<-function(x,path){con<-if(grepl('\\.gz$',path))gzfile(path,'wt')else file(path,'wt');on.exit(close(con));write.table(x,con,sep='\t',quote=FALSE,row.names=FALSE,na='')}
new_dds<-function(ct,nf,meta){d<-DESeq2::DESeqDataSetFromMatrix(ct,meta,~condition);DESeq2::normalizationFactors(d)<-nf;d}
fit_wald<-function(ct,nf,meta){d<-new_dds(ct,nf,meta);DESeq2::DESeq(d,test='Wald',fitType='parametric',betaPrior=FALSE,minReplicatesForReplace=Inf,parallel=TRUE,BPPARAM=BiocParallel::MulticoreParam(4,progressbar=FALSE),quiet=TRUE)}
wald_tables<-function(d){lapply(contrasts_fixed,function(pair){z<-as.data.frame(DESeq2::results(d,contrast=c('condition',pair),alpha=.05,pAdjustMethod='BH',independentFiltering=TRUE,cooksCutoff=TRUE));z$BH_all_finite<-p.adjust(z$pvalue,'BH');z$beta_converged<-S4Vectors::mcols(d)$betaConv;z$transcript_id<-rownames(z);z})}
lrt_tables<-function(d,meta){
 full<-model.matrix(~condition,meta)
 lapply(contrasts_fixed,function(pair){
  merged<-factor(ifelse(as.character(meta$condition)%in%pair,'pair','other'))
  reduced<-model.matrix(~merged);stopifnot(qr(full)$rank==3L,qr(reduced)$rank==2L,qr(cbind(full,reduced))$rank==3L)
  l<-DESeq2::nbinomLRT(d,full=full,reduced=reduced,quiet=TRUE)
  contrast<-unname(full[which(as.character(meta$condition)==pair[1])[1],]-full[which(as.character(meta$condition)==pair[2])[1],])
  stopifnot(length(contrast)==3L,contrast[1]==0,sum(abs(contrast))%in%c(1,2))
  z<-as.data.frame(DESeq2::results(l,contrast=contrast,alpha=.05,pAdjustMethod='BH',independentFiltering=TRUE,cooksCutoff=TRUE))
  rev<-DESeq2::results(l,contrast=-contrast,alpha=.05,pAdjustMethod='BH',independentFiltering=TRUE,cooksCutoff=TRUE)
  stopifnot(max(abs(rev$log2FoldChange+z$log2FoldChange),na.rm=TRUE)<1e-8,max(abs(rev$pvalue-z$pvalue),na.rm=TRUE)<1e-12)
  z$BH_all_finite<-p.adjust(z$pvalue,'BH');z$transcript_id<-rownames(z);z
 })
}
ql_tables<-function(ct,nf,meta,fixed_offset=NULL){
 design<-model.matrix(~0+condition,meta);colnames(design)<-levels(meta$condition)
 y<-edgeR::DGEList(ct)
 if(is.null(fixed_offset))y<-edgeR::scaleOffset(y,log(nf))else{stopifnot(identical(dim(fixed_offset),dim(nf)),all(is.finite(fixed_offset)));y$offset<-fixed_offset}
 delta<-as.matrix(y$offset)-log(nf);stopifnot(diff(range(delta))<1e-10)
 # edgeR v4 estimates a global NB dispersion plus gene-specific quasi-dispersions.
 fit<-edgeR::glmQLFit(y,design,robust=TRUE,legacy=FALSE,abundance.trend=TRUE)
 tables<-lapply(contrasts_fixed,function(pair){
  contrast<-rep(0,ncol(design));names(contrast)<-colnames(design);contrast[pair[1]]<-1;contrast[pair[2]]<--1
  z<-edgeR::glmQLFTest(fit,contrast=contrast)$table
  z$padj<-p.adjust(z$PValue,'BH');z$transcript_id<-rownames(z);z
 })
 list(tables=tables,fit=fit,offset_global_shift=mean(delta))
}
counts_features<-function(ct,nf,meta){
 ans<-data.frame(transcript_id=rownames(ct),all_mean_normalized=rowMeans(ct/nf),largest_sample_count_share=apply(ct,1,max)/pmax(1,rowSums(ct)))
 for(g in levels(meta$condition)){
  ans[[paste0(g,'_nonzero_samples')]]<-rowSums(ct[,meta$condition==g,drop=FALSE]>0)
  ans[[paste0(g,'_samples_ge10')]]<-rowSums(ct[,meta$condition==g,drop=FALSE]>=10)
  ans[[paste0(g,'_mean_normalized')]]<-rowMeans((ct/nf)[,meta$condition==g,drop=FALSE])
 }
 ans
}
fixtures<-function(){
 set.seed(887104);meta<-data.frame(condition=factor(rep(c('M','L','H'),each=4),levels=c('M','L','H')),row.names=paste0('s',1:12))
 mu<-matrix(rep(seq(100,1500,length.out=1000),12),1000,12);mu[1:25,meta$condition=='H']<-mu[1:25,meta$condition=='H']*16
 ct<-matrix(rnbinom(length(mu),mu=as.vector(mu),size=20),1000,12,dimnames=list(paste0('g',1:1000),rownames(meta)));storage.mode(ct)<-'integer'
 nf<-matrix(rep(seq(.8,1.2,length.out=12),each=1000),1000,12,dimnames=dimnames(ct))
 w<-fit_wald(ct,nf,meta);wt<-wald_tables(w);lt<-lrt_tables(w,meta);q<-ql_tables(ct,nf,meta)
 stopifnot(all(wt$H_vs_M$log2FoldChange[1:25]>0),all(lt$H_vs_M$log2FoldChange[1:25]>0),all(q$tables$H_vs_M$logFC[1:25]>0),sum(lt$H_vs_M$padj[1:25]<.05,na.rm=TRUE)>=23,sum(q$tables$H_vs_M$padj[1:25]<.05,na.rm=TRUE)>=23)
 # A contrast reversal must preserve test P values and invert effects.
 design<-model.matrix(~0+condition,meta);colnames(design)<-levels(meta$condition)
 rev<-edgeR::glmQLFTest(q$fit,contrast=c(M=1,L=0,H=-1))$table
 stopifnot(max(abs(rev$PValue-q$tables$H_vs_M$PValue))<1e-12,max(abs(rev$logFC+q$tables$H_vs_M$logFC))<1e-10)
 # Frozen factors must be preserved exactly by the clean DESeq2 constructor.
 stopifnot(identical(DESeq2::counts(w),ct),identical(DESeq2::normalizationFactors(w),nf),identical(rownames(q$tables$H_vs_M),rownames(ct)))
 # Removing a column changes row means: subset the original full-data offsets directly.
 set.seed(91851);nf_variable<-nf*matrix(exp(rnorm(length(nf),sd=.4)),nrow(nf),ncol(nf));nf_variable<-nf_variable/exp(rowMeans(log(nf_variable)))
 full_y<-edgeR::scaleOffset(edgeR::DGEList(ct),log(nf_variable));full_offset<-as.matrix(full_y$offset)
 full_delta<-full_offset-log(nf_variable);stopifnot(diff(range(full_delta))<1e-10)
 selected<-2:12
 # Re-scaling this subset would change gene-specific offsets; the fixed subset must not.
 resc<-edgeR::scaleOffset(edgeR::DGEList(ct[,selected]),log(nf_variable[,selected]));stopifnot(diff(range(as.matrix(resc$offset)-log(nf_variable[,selected])))>1e-4)
 fixed<-full_offset[,selected,drop=FALSE];q_subset<-ql_tables(ct[,selected,drop=FALSE],nf_variable[,selected,drop=FALSE],meta[selected,,drop=FALSE],fixed_offset=fixed)
 stopifnot(diff(range(fixed-log(nf_variable[,selected])))<1e-10,identical(rownames(q_subset$tables$H_vs_M),rownames(ct)))
 list(status='passed',known_effect_and_direction=TRUE,contrast_reversal=TRUE,one_df_pairwise_LRT=TRUE,normalization_factors_preserved=TRUE,edgeR_offset_changes_only_by_global_constant=TRUE,edgeR_v4_robust_QL=TRUE,non_centered_leave_one_out_fixture=TRUE,full_offset_subsetting_without_renormalization=TRUE)
}
