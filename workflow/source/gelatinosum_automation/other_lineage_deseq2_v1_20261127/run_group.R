args<-commandArgs(trailingOnly=TRUE);stopifnot(length(args)==2)
suppressPackageStartupMessages(library(DESeq2));suppressPackageStartupMessages(library(jsonlite));suppressPackageStartupMessages(library(BiocParallel))
options(stringsAsFactors=FALSE,digits=17)
p<-read_json(args[1],simplifyVector=TRUE);task<-as.integer(args[2]);cfg<-p$cohorts[task+1L,];run<-file.path(p$run,cfg$name)
stopifnot(as.character(packageVersion('DESeq2'))=='1.50.2',task%in%0:2)
meta<-read.delim(p$metadata$path,check.names=FALSE)
stopifnot(nrow(meta)==12L,!anyDuplicated(meta$sample_id),all(table(meta$condition)==4),all(meta$independent_culture_flasks_per_condition==4))
meta$condition<-factor(meta$condition,levels=c('M','L','H'));rownames(meta)<-meta$sample_id
X<-model.matrix(~condition,meta);stopifnot(qr(X)$rank==3L,nrow(X)-qr(X)$rank==9L)
write_tsv<-function(x,f){con<-gzfile(f,'wt');on.exit(close(con));write.table(x,con,sep='\t',row.names=FALSE,quote=FALSE,na='')}
write_matrix<-function(m,f)write_tsv(data.frame(transcript_id=rownames(m),m,check.names=FALSE),file.path(run,'results',f))
getres<-function(d,a,b,filter=TRUE)results(d,contrast=c('condition',a,b),alpha=.05,pAdjustMethod='BH',independentFiltering=filter,cooksCutoff=TRUE)
maxdiff<-function(x){x<-x[is.finite(x)];if(length(x))max(abs(x)) else 0}
wald_audit<-function(r){
 ok<-is.finite(r$stat)&is.finite(r$pvalue);stopifnot(sum(ok)>0,maxdiff(r$pvalue[ok]-2*pnorm(abs(r$stat[ok]),lower.tail=FALSE))<2e-12)
 ok<-is.finite(r$padj);if(sum(ok)>0)stopifnot(maxdiff(r$padj[ok]-p.adjust(r$pvalue[ok],'BH'))<2e-12)
}
# Known-direction, reverse-contrast and native-statistic controls use artificial data.
set.seed(20261127);means<-matrix(100,500,12);means[1:20,meta$condition=='H']<-1200;means[21:40,meta$condition=='L']<-1200
sim<-matrix(rnbinom(length(means),mu=as.vector(means),size=30),500,dimnames=list(paste0('fixture_',1:500),meta$sample_id))
fd<-DESeq(DESeqDataSetFromMatrix(sim,meta,~condition),quiet=TRUE,minReplicatesForReplace=Inf)
fr<-getres(fd,'H','M');fl<-getres(fd,'L','M');rev<-getres(fd,'M','H');wald_audit(fr);wald_audit(fl)
stopifnot(all(fr$log2FoldChange[1:20]>0),all(fl$log2FoldChange[21:40]>0),sum(fr$padj[1:20]<.05,na.rm=TRUE)>=18,sum(fl$padj[21:40]<.05,na.rm=TRUE)>=18,
 maxdiff(fr$log2FoldChange+rev$log2FoldChange)<1e-8,maxdiff(fr$pvalue-rev$pvalue)<1e-10)
write_json(list(status='passed',known_direction_H_M=TRUE,known_direction_L_M=TRUE,reverse_contrast=TRUE,Wald_BH_arithmetic=TRUE),file.path(run,'synthetic_validation.json'),auto_unbox=TRUE)
rm(means,sim,fd,fr,fl,rev);gc()
ids<-readLines(cfg$ids_path);stopifnot(length(ids)==cfg$transcripts,!anyDuplicated(ids),all(nzchar(ids)))
ct<-matrix(0,length(ids),12,dimnames=list(ids,meta$sample_id));el<-ct;ab<-ct
full_ids<-NULL;full_lengths<-NULL;input_checks<-list()
for(j in seq_len(12)){
 item<-p$quantifications[p$quantifications$sample==meta$sample_id[j],];stopifnot(nrow(item)==1)
 z<-read.delim(item$path,check.names=FALSE)
 stopifnot(identical(names(z),c('Name','Length','EffectiveLength','TPM','NumReads')),nrow(z)==700854L,!anyDuplicated(z$Name),
 all(is.finite(as.matrix(z[,-1]))),all(z$EffectiveLength>0),all(z$NumReads>=0),all(z$TPM>=0))
 if(j==1){full_ids<-z$Name;full_lengths<-z$Length}else stopifnot(length(full_ids)==nrow(z),all(full_ids==z$Name),all(full_lengths==z$Length))
 ix<-match(ids,z$Name);stopifnot(!anyNA(ix),all(ids==z$Name[ix]))
 ct[,j]<-z$NumReads[ix];el[,j]<-z$EffectiveLength[ix];ab[,j]<-z$TPM[ix]
 input_checks[[meta$sample_id[j]]]<-list(complete_reference_rows=nrow(z),selected_rows=length(ix),all_assigned_estimated_fragments=sum(z$NumReads),selected_estimated_fragments=sum(z$NumReads[ix]))
}
rm(z,full_ids,full_lengths);gc()
write_matrix(ct,'original_estimated_counts.tsv.gz');write_matrix(el,'original_effective_lengths.tsv.gz')
dds<-DESeqDataSetFromTximport(list(counts=ct,abundance=ab,length=el,countsFromAbundance='no'),meta,~condition)
stopifnot(all(rownames(dds)==ids),all(colnames(dds)==meta$sample_id),all(counts(dds)==round(ct)),all(abs(counts(dds)-ct)<=.5+1e-8))
positive_all<-sum(rowSums(counts(dds)>0)==12L);stopifnot(positive_all>0)
dds<-estimateSizeFactors(dds,type='ratio');nf<-normalizationFactors(dds)
stopifnot(all(is.finite(nf)),all(nf>0))
write_matrix(counts(dds),'rounded_counts_all_members.tsv.gz');write_matrix(nf,'normalization_factors_all_members.tsv.gz')
eligible<-rowSums(counts(dds)>=10)>=4L
diag<-data.frame(transcript_id=ids,tested_prefilter=eligible,count_filter_samples_ge10=rowSums(counts(dds)>=10))
write_tsv(diag,file.path(run,'results/prefilter.tsv.gz'))
stopifnot(sum(eligible)>50)
lib<-data.frame(sample_id=meta$sample_id,condition=as.character(meta$condition),original_estimated_fragments=colSums(ct),rounded_counts=colSums(counts(dds)),
 geometric_mean_normalization_factor=exp(colMeans(log(nf))),prefilter_pass_counts=colSums(counts(dds)[eligible,,drop=FALSE]))
write.table(lib,file.path(run,'results/library_diagnostics.tsv'),sep='\t',row.names=FALSE,quote=FALSE)
rm(ct,el,ab);gc()
d<-dds[eligible,];rm(dds);gc()
bp<-MulticoreParam(workers=as.integer(Sys.getenv('SLURM_CPUS_PER_TASK','4')),progressbar=FALSE)
d<-DESeq(d,test='Wald',fitType='parametric',betaPrior=FALSE,minReplicatesForReplace=Inf,parallel=TRUE,BPPARAM=bp)
stopifnot(all(normalizationFactors(d)==nf[eligible,,drop=FALSE]))
saveRDS(d,file.path(run,'results/DESeq2_fitted_model.rds'),compress=TRUE)
pdf(file.path(run,'results/dispersion_diagnostic.pdf'));plotDispEsts(d);dev.off()
nrm<-counts(d,normalized=TRUE);write_matrix(nrm,'normalized_counts_fitted.tsv.gz')
vsd<-varianceStabilizingTransformation(d,blind=FALSE);vv<-assay(vsd);write_matrix(vv,'VST_fitted.tsv.gz')
selected<-head(order(apply(vv,1,var),decreasing=TRUE),min(500L,nrow(vv)))
pc<-prcomp(t(vv[selected,,drop=FALSE]),center=TRUE,scale.=FALSE);pct<-100*pc$sdev^2/sum(pc$sdev^2)
pcs<-data.frame(sample_id=meta$sample_id,condition=as.character(meta$condition),pc$x[,1:4,drop=FALSE]);write.table(pcs,file.path(run,'results/PCA_scores.tsv'),sep='\t',row.names=FALSE,quote=FALSE)
writeLines(rownames(vv)[selected],file.path(run,'results/PCA_feature_ids.txt'))
pdf(file.path(run,'results/PCA_diagnostic.pdf'),width=7,height=6)
cols<-c(H='#a24c46',M='#6e7f37',L='#41779d');plot(pc$x[,1],pc$x[,2],col=cols[as.character(meta$condition)],pch=19,xlab=sprintf('PC1 (%.1f%%)',pct[1]),ylab=sprintf('PC2 (%.1f%%)',pct[2]),main=cfg$display_name)
text(pc$x[,1],pc$x[,2],labels=meta$sample_id,pos=3,cex=.8);legend('topright',legend=c('High','Medium','Low'),col=cols[c('H','M','L')],pch=19,bty='n');dev.off()
rm(vsd,vv);gc();summaries<-list()
for(pair in list(c('H','M'),c('L','M'),c('H','L'))){
 a<-pair[1];b<-pair[2];nm<-paste(a,'vs',b,sep='_');r<-getres(d,a,b);rev<-getres(d,b,a);wald_audit(r)
 stopifnot(all(is.na(r$pvalue)==is.na(rev$pvalue)),all(is.na(r$log2FoldChange)==is.na(rev$log2FoldChange)),
  maxdiff(r$log2FoldChange+rev$log2FoldChange)<1e-8,maxdiff(r$pvalue-rev$pvalue)<1e-10)
 out<-diag
 for(k in names(as.data.frame(r))){out[[k]]<-NA_real_;out[eligible,k]<-as.data.frame(r)[[k]]}
 out$reference_bin<-cfg$name;out$contrast<-nm;out$comparison_priority<-ifelse(nm=='H_vs_L','secondary','primary')
 out$FDR05<-!is.na(out$padj)&out$padj<.05
 out$direction<-ifelse(is.na(out$log2FoldChange),'not_tested',ifelse(out$log2FoldChange>0,'up',ifelse(out$log2FoldChange<0,'down','zero')))
 out$mean_normalized_A<-NA_real_;out$mean_normalized_B<-NA_real_
 out$mean_normalized_A[eligible]<-rowMeans(nrm[,meta$condition==a,drop=FALSE]);out$mean_normalized_B[eligible]<-rowMeans(nrm[,meta$condition==b,drop=FALSE])
 out$test_status<-ifelse(!eligible,'low_count_prefilter',ifelse(is.na(out$pvalue),'pvalue_unavailable_outlier_or_fit',ifelse(is.na(out$padj),'independent_filtered','tested_with_padj')))
 out$FDR_testing_family<-'Within this prespecified RNA bin and contrast; native independent filtering'
 write_tsv(out,file.path(run,paste0('results/',nm,'.all.tsv.gz')))
 write_tsv(out[out$FDR05,],file.path(run,paste0('results/',nm,'.FDR05.tsv.gz')))
 pdf(file.path(run,paste0('results/',nm,'.MA.pdf')));plotMA(r,alpha=.05,main=paste(cfg$display_name,nm));dev.off()
 summaries[[nm]]<-list(retained=nrow(out),prefilter=sum(eligible),p_available=sum(!is.na(out$pvalue)),q_available=sum(!is.na(out$padj)),
  up=sum(out$FDR05&out$direction=='up'),down=sum(out$FDR05&out$direction=='down'),independent_filter_threshold=unname(metadata(r)$filterThreshold))
 message('FINISHED ',cfg$name,' ',nm)
}
write_json(list(status='complete',reference_bin=cfg$name,scope='Exploratory RNA-bin transcript differences; not named-species regulation',samples=meta$sample_id,
 normalization='Effective-length factors and ratio scaling estimated within this complete bin before count filtering',positive_count_features_all12=positive_all,
 DESeq2=as.character(packageVersion('DESeq2')),R=R.version.string,actual_dispersion_fit=attr(dispersionFunction(d),'fitType'),summaries=summaries,
 input_checks=input_checks,PCA_variance_percent=pct[1:4],integer_count_adapter_verified=TRUE,all12_retained=TRUE,automatic_count_replacement=FALSE),
 file.path(run,'results/R_summary.json'),auto_unbox=TRUE,pretty=TRUE,digits=17)
writeLines(capture.output(sessionInfo()),file.path(run,'results/R_sessionInfo.txt'))
