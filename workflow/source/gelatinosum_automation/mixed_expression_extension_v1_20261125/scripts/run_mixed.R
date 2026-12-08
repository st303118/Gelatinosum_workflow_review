args<-commandArgs(trailingOnly=TRUE);stopifnot(length(args)==1)
suppressPackageStartupMessages(library(DESeq2));suppressPackageStartupMessages(library(jsonlite));suppressPackageStartupMessages(library(BiocParallel))
options(stringsAsFactors=FALSE,digits=17)
p<-read_json(args[1],simplifyVector=TRUE);run<-p$run
stopifnot(as.character(packageVersion('DESeq2'))=='1.50.2')
meta<-read.delim(p$metadata,check.names=FALSE)
stopifnot(nrow(meta)==12L,!anyDuplicated(meta$sample_id),all(table(meta$condition)==4),all(meta$independent_culture_flasks_per_condition==4))
meta$condition<-factor(meta$condition,levels=c('M','L','H'));rownames(meta)<-meta$sample_id
X<-model.matrix(~condition,meta);stopifnot(qr(X)$rank==3,nrow(X)-qr(X)$rank==9)
write_tsv<-function(x,f){con<-gzfile(f,'wt');on.exit(close(con));write.table(x,con,sep='\t',row.names=FALSE,quote=FALSE,na='')}
getres<-function(d,a,b)results(d,contrast=c('condition',a,b),alpha=.05,pAdjustMethod='BH',independentFiltering=TRUE,cooksCutoff=TRUE)
wald_audit<-function(r){
 ok<-is.finite(r$stat)&is.finite(r$pvalue);stopifnot(max(abs(r$pvalue[ok]-2*pnorm(abs(r$stat[ok]),lower.tail=FALSE)),0)<2e-12)
 ok<-is.finite(r$padj);stopifnot(max(abs(r$padj[ok]-p.adjust(r$pvalue[ok],'BH')),0)<2e-12)
}
set.seed(20261125);means<-matrix(100,500,12);means[1:20,meta$condition=='H']<-1500
sim<-matrix(rnbinom(length(means),mu=as.vector(means),size=30),500,dimnames=list(paste0('fixture_',1:500),meta$sample_id))
fd<-DESeq(DESeqDataSetFromMatrix(sim,meta,~condition),quiet=TRUE,minReplicatesForReplace=Inf)
fr<-getres(fd,'H','M');fv<-getres(fd,'M','H');wald_audit(fr)
stopifnot(all(fr$log2FoldChange[1:20]>0),sum(fr$padj[1:20]<.05,na.rm=TRUE)>=18,max(abs(fr$log2FoldChange+fv$log2FoldChange),na.rm=TRUE)<1e-8,max(abs(fr$pvalue-fv$pvalue),na.rm=TRUE)<1e-10)
write_json(list(status='passed',known_direction=TRUE,reverse_contrast=TRUE,Wald_BH_arithmetic=TRUE),file.path(run,'synthetic_validation.json'),auto_unbox=TRUE)
rm(means,sim,fd,fr,fv);gc()
ct<-matrix(0,p$expected_transcripts,12,dimnames=list(NULL,meta$sample_id));el<-ct;ab<-ct
ids<-NULL;seq_lengths<-NULL
for(j in seq_len(12)){
 qrow<-p$quantifications[p$quantifications$sample==meta$sample_id[j],];stopifnot(nrow(qrow)==1)
 z<-read.delim(qrow$path,check.names=FALSE)
 stopifnot(identical(names(z),c('Name','Length','EffectiveLength','TPM','NumReads')),nrow(z)==p$expected_transcripts,!anyDuplicated(z$Name),all(is.finite(as.matrix(z[,-1]))),all(z$EffectiveLength>0),all(z$NumReads>=0),all(z$TPM>=0))
 if(j==1){ids<-z$Name;seq_lengths<-z$Length}else stopifnot(identical(ids,z$Name),identical(seq_lengths,z$Length))
 ct[,j]<-z$NumReads;el[,j]<-z$EffectiveLength;ab[,j]<-z$TPM
};rownames(ct)<-ids;rownames(el)<-ids;rownames(ab)<-ids
# Audit the adapter against the already verified focal analysis before changing normalization.
old<-readRDS(p$focal_RDS)$dds;stopifnot(identical(colnames(old),meta$sample_id),all(rownames(old)%in%ids),all(counts(old)==round(ct[rownames(old),,drop=FALSE])))
rm(old,z);gc()
dds<-DESeqDataSetFromTximport(list(counts=ct,abundance=ab,length=el,countsFromAbundance='no'),meta,~condition)
stopifnot(identical(dimnames(counts(dds)),dimnames(ct)),all(counts(dds)==round(ct)))
dds<-estimateSizeFactors(dds,type='ratio');nf<-normalizationFactors(dds)
stopifnot(all(is.finite(nf)),all(nf>0));eligible<-rowSums(counts(dds)>=10)>=4L
diag<-data.frame(transcript_id=ids,tested_prefilter=eligible,count_filter_samples_ge10=rowSums(counts(dds)>=10))
write_tsv(diag,file.path(run,'results/prefilter.tsv.gz'))
rm(ct,el,ab);gc()
d<-dds[eligible,];rm(dds);gc()
bp<-MulticoreParam(workers=as.integer(Sys.getenv('SLURM_CPUS_PER_TASK','8')),progressbar=FALSE)
d<-DESeq(d,test='Wald',fitType='parametric',betaPrior=FALSE,minReplicatesForReplace=Inf,parallel=TRUE,BPPARAM=bp)
stopifnot(identical(normalizationFactors(d),nf[eligible,,drop=FALSE]))
saveRDS(d,file.path(run,'results/mixed_DESeq2_fitted_model.rds'),compress=TRUE)
pdf(file.path(run,'results/dispersion_diagnostic.pdf'));plotDispEsts(d);dev.off()
nrm<-counts(d,normalized=TRUE);summary<-list()
for(pair in list(c('H','M'),c('L','M'),c('H','L'))){
 a<-pair[1];b<-pair[2];nm<-paste(a,'vs',b,sep='_');r<-getres(d,a,b);rev<-getres(d,b,a);wald_audit(r)
 stopifnot(max(abs(r$log2FoldChange+rev$log2FoldChange),na.rm=TRUE)<1e-8,max(abs(r$pvalue-rev$pvalue),na.rm=TRUE)<1e-10)
 out<-diag
 for(k in names(as.data.frame(r))){out[[k]]<-NA_real_;out[eligible,k]<-as.data.frame(r)[[k]]}
 out$contrast<-nm;out$FDR05<-!is.na(out$padj)&out$padj<.05
 out$direction<-ifelse(is.na(out$log2FoldChange),'not_tested',ifelse(out$log2FoldChange>0,'up','down'))
 out$mean_normalized_A<-NA_real_;out$mean_normalized_B<-NA_real_
 out$mean_normalized_A[eligible]<-rowMeans(nrm[,meta$condition==a,drop=FALSE]);out$mean_normalized_B[eligible]<-rowMeans(nrm[,meta$condition==b,drop=FALSE])
 out$test_status<-ifelse(!eligible,'low_count_prefilter',ifelse(is.na(out$pvalue),'pvalue_unavailable_outlier_or_fit',ifelse(is.na(out$padj),'independent_filtered','tested_with_padj')))
 write_tsv(out,file.path(run,paste0('results/',nm,'.all.tsv.gz')))
 write_tsv(out[out$FDR05,],file.path(run,paste0('results/',nm,'.FDR05.tsv.gz')))
 summary[[nm]]<-list(retained=nrow(out),prefilter=sum(eligible),p_available=sum(!is.na(out$pvalue)),q_available=sum(!is.na(out$padj)),up=sum(out$FDR05&out$direction=='up'),down=sum(out$FDR05&out$direction=='down'),independent_filter_threshold=unname(metadata(r)$filterThreshold))
 message('FINISHED ',nm)
}
write_json(list(status='complete',scope='Exploratory full mixed assembly; not a replacement host model',samples=meta$sample_id,normalization='Full mixed assembly effective-length factors before count filter',DESeq2=as.character(packageVersion('DESeq2')),R=R.version.string,actual_dispersion_fit=attr(dispersionFunction(d),'fitType'),summaries=summary,focal_integer_count_adapter_identity=TRUE,all12_retained=TRUE,automatic_count_replacement=FALSE),file.path(run,'results/R_summary.json'),auto_unbox=TRUE,pretty=TRUE,digits=17)
writeLines(capture.output(sessionInfo()),file.path(run,'results/R_sessionInfo.txt'))
