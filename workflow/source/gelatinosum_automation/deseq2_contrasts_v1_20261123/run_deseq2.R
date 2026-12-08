args<-commandArgs(trailingOnly=TRUE);stopifnot(length(args)==1)
suppressPackageStartupMessages(library(DESeq2));suppressPackageStartupMessages(library(jsonlite));suppressPackageStartupMessages(library(BiocParallel))
options(stringsAsFactors=FALSE,digits=17)
p<-read_json(args[1],simplifyVector=TRUE);run<-p$run
stopifnot(as.character(packageVersion('DESeq2'))=='1.50.2')
meta<-read.delim(p$metadata,check.names=FALSE)
stopifnot(!anyDuplicated(meta$sample_id),nrow(meta)==12,all(table(meta$condition)==4),!anyDuplicated(meta$analysis_culture_unit),all(meta$independent_culture_flasks_per_condition==4))
meta$condition<-factor(meta$condition,levels=c('M','L','H'));rownames(meta)<-meta$sample_id
X<-model.matrix(~condition,meta);stopifnot(qr(X)$rank==3,ncol(X)==3,nrow(X)-qr(X)$rank==9)
write_tsv<-function(x,f){con<-if(grepl('gz$',f))gzfile(f,'wt')else file(f,'wt');on.exit(close(con));write.table(x,con,sep='\t',row.names=FALSE,quote=FALSE,na='')}
wald_audit<-function(r){
  ok<-is.finite(r$stat)&is.finite(r$pvalue)
  stopifnot(max(abs(r$pvalue[ok]-2*pnorm(abs(r$stat[ok]),lower.tail=FALSE)),0)<2e-12)
  ok<-is.finite(r$padj);stopifnot(max(abs(r$padj[ok]-p.adjust(r$pvalue[ok],method='BH')),0)<2e-12)
  ok<-is.finite(r$stat)&is.finite(r$lfcSE)&r$lfcSE>0
  stopifnot(max(abs(r$stat[ok]-r$log2FoldChange[ok]/r$lfcSE[ok]),0)<2e-9)
}
getres<-function(d,a,b)results(d,contrast=c('condition',a,b),alpha=.05,pAdjustMethod='BH',independentFiltering=TRUE,cooksCutoff=TRUE)
# A real count-model boundary fixture checks direction, contrast reversal and BH arithmetic before production.
set.seed(20261123);means<-matrix(100,500,12);means[1:20,meta$condition=='H']<-1500;means[21:40,meta$condition=='L']<-1500
sim<-matrix(rnbinom(length(means),mu=as.vector(means),size=30),nrow=500,dimnames=list(paste0('fixture_',1:500),meta$sample_id))
fd<-DESeqDataSetFromMatrix(sim,meta,~condition);fd<-DESeq(fd,quiet=TRUE,minReplicatesForReplace=Inf)
fr<-getres(fd,'H','M');fv<-getres(fd,'M','H');wald_audit(fr)
stopifnot(all(fr$log2FoldChange[1:20]>0),sum(fr$padj[1:20]<.05,na.rm=TRUE)>=18,max(abs(fr$log2FoldChange+fv$log2FoldChange),na.rm=TRUE)<1e-8,max(abs(fr$pvalue-fv$pvalue),na.rm=TRUE)<1e-10)
write_json(list(status='passed',known_direction_controls=20,BH_and_normal_Wald_reconstruction=TRUE,reverse_contrast_sign_and_pvalue=TRUE),file.path(run,'synthetic_validation.json'),auto_unbox=TRUE,pretty=TRUE)
rm(fd,fr,fv,means,sim);gc()
summaries<-list();full_nf<-NULL;full_ct<-NULL;contrasts<-list(c('H','M'),c('L','M'),c('H','L'))
bp<-MulticoreParam(workers=as.integer(Sys.getenv('SLURM_CPUS_PER_TASK','4')),progressbar=FALSE)
for(resource in c('inclusive','conservative')){
 message('START_RESOURCE ',resource)
 saved<-readRDS(p$RDS_inputs[[resource]]$path);old<-saved$dds
 stopifnot(identical(colnames(old),meta$sample_id),nrow(old)==if(resource=='inclusive')35681L else 1363L)
 ct<-counts(old);nf<-normalizationFactors(old);stopifnot(all(is.finite(nf)),all(nf>0),all(ct>=0),all(ct==round(ct)))
 if(resource=='inclusive'){full_nf<-nf;full_ct<-ct}else{stopifnot(identical(ct,full_ct[rownames(ct),,drop=FALSE]),identical(nf,full_nf[rownames(nf),,drop=FALSE]))}
 nrm<-ct/nf;eligible<-rowSums(ct>=10)>=4L;stopifnot(sum(eligible)>100L)
 d<-DESeqDataSetFromMatrix(ct[eligible,,drop=FALSE],meta,~condition);normalizationFactors(d)<-nf[eligible,,drop=FALSE]
 d<-DESeq(d,test='Wald',fitType='parametric',betaPrior=FALSE,minReplicatesForReplace=Inf,parallel=TRUE,BPPARAM=bp)
 stopifnot(identical(counts(d),ct[eligible,,drop=FALSE]),identical(normalizationFactors(d),nf[eligible,,drop=FALSE]))
 dest<-file.path(run,'results',resource);dir.create(dest,recursive=TRUE)
 saveRDS(d,file.path(dest,'DESeq2_fitted_model.rds'),compress=TRUE)
 pdf(file.path(dest,'dispersion_diagnostic.pdf'),width=7,height=6);plotDispEsts(d,main=paste(resource,'condition-aware dispersion fit'));dev.off()
 diag<-data.frame(transcript_id=rownames(ct),tested_prefilter=eligible,count_filter_samples_ge10=rowSums(ct>=10),all12_mean_normalized_count=rowMeans(nrm))
 dg<-as.data.frame(mcols(d));diag$dispersion<-NA_real_;diag$dispersion[eligible]<-dispersions(d);diag$beta_converged<-NA;diag$beta_converged[eligible]<-dg$betaConv
 diag$max_Cooks<-NA_real_;diag$max_Cooks[eligible]<-dg$maxCooks
 write_tsv(diag,file.path(dest,'model_diagnostics.tsv.gz'))
 for(pair in contrasts){
  a<-pair[1];b<-pair[2];cname<-paste(a,'vs',b,sep='_');r<-getres(d,a,b);rr<-getres(d,b,a);wald_audit(r)
  ok<-is.finite(r$log2FoldChange)&is.finite(rr$log2FoldChange);stopifnot(max(abs(r$log2FoldChange[ok]+rr$log2FoldChange[ok]),0)<1e-8)
  ok<-is.finite(r$pvalue)&is.finite(rr$pvalue);stopifnot(max(abs(r$pvalue[ok]-rr$pvalue[ok]),0)<1e-10)
  out<-diag;out$resource<-resource;out$contrast<-cname;out$comparison_priority<-if(cname=='H_vs_L')'secondary'else'primary'
  vals<-as.data.frame(r)
  for(k in names(vals)){out[[k]]<-NA_real_;out[eligible,k]<-vals[[k]]}
  out$mean_normalized_A<-rowMeans(nrm[,meta$condition==a,drop=FALSE]);out$mean_normalized_B<-rowMeans(nrm[,meta$condition==b,drop=FALSE])
  out$Wald95_log2FC_low<-out$log2FoldChange-qnorm(.975)*out$lfcSE;out$Wald95_log2FC_high<-out$log2FoldChange+qnorm(.975)*out$lfcSE
  out$FDR05<-!is.na(out$padj)&out$padj<.05;out$FDR05_twofold<-out$FDR05&abs(out$log2FoldChange)>=1
  out$direction<-ifelse(is.na(out$log2FoldChange),'not_tested',ifelse(out$log2FoldChange>0,'up',ifelse(out$log2FoldChange<0,'down','zero')))
  out$test_status<-ifelse(!eligible,'low_count_prefilter',ifelse(is.na(out$pvalue),'pvalue_unavailable_outlier_or_fit',ifelse(is.na(out$padj),'independent_filtered','tested_with_padj')))
  out$test_status[rowSums(ct)==0]<-'all_zero_counts'
  write_tsv(out,file.path(dest,paste0(cname,'.all_transcripts.tsv.gz')))
  write_tsv(out[out$FDR05,],file.path(dest,paste0(cname,'.FDR05.tsv.gz')))
  write_tsv(out[out$FDR05_twofold,],file.path(dest,paste0(cname,'.FDR05_twofold.tsv.gz')))
  row<-list(resource=resource,contrast=cname,retained_transcripts=nrow(out),prefilter_passed=sum(eligible),pvalues_available=sum(!is.na(out$pvalue)),padj_available=sum(!is.na(out$padj)),FDR05_up=sum(out$FDR05&out$direction=='up'),FDR05_down=sum(out$FDR05&out$direction=='down'),FDR05_twofold_up=sum(out$FDR05_twofold&out$direction=='up'),FDR05_twofold_down=sum(out$FDR05_twofold&out$direction=='down'),independent_filter_threshold=unname(metadata(r)$filterThreshold),actual_dispersion_fit=attr(dispersionFunction(d),'fitType'))
  summaries[[length(summaries)+1L]]<-row
  write_json(list(contrast=cname,alpha=.05,p_adjust_method='BH',multiple_testing_scope='This contrast and resource separately; no global six-comparison FDR claim',null_hypothesis='log2 fold change equals zero',twofold_subset='Post-test abs(unshrunk log2FoldChange)>=1; not a test against a twofold null',filter_metadata=metadata(r),cooks_cutoff='DESeq2 default; no sample removal; no count replacement',reverse_contrast_check='passed',wald_and_BH_audit='passed'),file.path(dest,paste0(cname,'.test_metadata.json')),auto_unbox=TRUE,pretty=TRUE,digits=17)
  message('FINISHED_CONTRAST ',resource,' ',cname)
 }
 rm(saved,old,d);gc()
}
write_json(list(status='DESeq2_Wald_tests_complete',DESeq2_version=as.character(packageVersion('DESeq2')),R_version=R.version.string,design='~ condition',reference_level='M',independent_flasks_per_condition=4,experimental_design_source=p$design_correction,samples=meta$sample_id,normalization='Existing inclusive-derived effective-length factors shared unchanged with conservative subset; original integer count adapter reused, not normalized/VST observations',prefilter='Derived original count >=10 in >=4 of12 libraries, condition-blind',alpha=.05,multiple_testing='BH separately for each resource/contrast',lfc_shrinkage='none; maximum-likelihood coefficient and standard error exported',summaries=summaries),file.path(run,'results/R_summary.json'),pretty=TRUE,auto_unbox=TRUE,digits=17)
writeLines(capture.output(sessionInfo()),file.path(run,'results/R_sessionInfo.txt'))
message('DESEQ2_ALL_SIX_COMPARISONS_COMPLETE')
