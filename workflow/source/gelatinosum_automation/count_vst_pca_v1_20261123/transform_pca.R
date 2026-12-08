args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1)
run <- normalizePath(args[1], mustWork=TRUE)
suppressPackageStartupMessages(library(DESeq2))
suppressPackageStartupMessages(library(jsonlite))
options(stringsAsFactors=FALSE, digits=17)
# Reproduce blind=TRUE's intercept-only fit explicitly, retaining the fitted
# object so its actual parametric/local/mean fit type can be recorded.
intercept_vst <- function(dds) {
  stopifnot(identical(as.character(design(dds)),c('~','1')))
  dds <- estimateDispersionsGeneEst(dds,quiet=TRUE)
  dds <- estimateDispersionsFit(dds,fitType='parametric',quiet=TRUE)
  list(dds=dds,vsd=varianceStabilizingTransformation(dds,blind=FALSE))
}
set.seed(20261123)
test_counts<-matrix(rnbinom(12000,mu=100,size=3),ncol=12)
rownames(test_counts)<-paste0('fixture_',1:1000);colnames(test_counts)<-paste0('S',1:12)
test_dds<-DESeqDataSetFromMatrix(test_counts,DataFrame(row.names=colnames(test_counts)),~1)
test_dds<-estimateSizeFactors(test_dds)
test_explicit<-intercept_vst(test_dds)
test_blind<-varianceStabilizingTransformation(test_dds,blind=TRUE,fitType='parametric')
stopifnot(max(abs(assay(test_explicit$vsd)-assay(test_blind)))<1e-10)
message('SELF_TEST_INTERCEPT_VST_EQUALS_NATIVE_BLIND_TRUE_PASSED')
rm(test_counts,test_dds,test_explicit,test_blind)

readmat <- function(name) {
  z <- read.delim(file.path(run,'inputs',name),check.names=FALSE)
  stopifnot(!anyDuplicated(z[[1]])); ans <- as.matrix(z[,-1,drop=FALSE]); rownames(ans) <- z[[1]]; storage.mode(ans)<-'double'; ans
}
write_table <- function(x,p) write.table(x,p,sep='\t',quote=FALSE,row.names=FALSE,na='')
write_matrix <- function(x,p) {con<-gzfile(p,'wt');on.exit(close(con));write_table(data.frame(transcript_id=rownames(x),x,check.names=FALSE),con)}
counts <- readmat('inclusive_counts.tsv'); lengths <- readmat('inclusive_effective_lengths.tsv'); tpm <- readmat('inclusive_TPM.tsv')
metadata <- read.delim(file.path(run,'inputs','sample_metadata.tsv'),check.names=FALSE)
stopifnot(identical(colnames(counts),metadata$sample_id),identical(dimnames(counts),dimnames(lengths)),identical(dimnames(counts),dimnames(tpm)),nrow(counts)==35681L, ncol(counts)==12L,all(is.finite(counts)),all(counts>=0),all(is.finite(lengths)),all(lengths>0))
rownames(metadata)<-metadata$sample_id
# Same API used by tximport workflows; the original Salmon columns were imported
# by the bound Python reader. tximport itself is not installed or invoked.
txi <- list(counts=counts,abundance=tpm,length=lengths,countsFromAbundance='no')
dds_full <- DESeqDataSetFromTximport(txi,colData=metadata,design=~1)
dds_full <- estimateSizeFactors(dds_full,type='ratio')
full_nf <- normalizationFactors(dds_full)
stopifnot(all(is.finite(full_nf)),all(full_nf>0))
conservative <- readLines(file.path(run,'inputs','conservative.ids.txt'))
stopifnot(length(conservative)==1363L,!anyDuplicated(conservative),all(conservative%in%rownames(counts)))
all_stats<-list()
for(mode in c('inclusive','conservative')) {
  message('START_SET ',mode)
  ids <- if(mode=='inclusive') rownames(counts) else rownames(counts)[rownames(counts)%in%conservative]
  dds <- dds_full[ids,]
  # The conservative view inherits the inclusive reference's normalization.
  normalizationFactors(dds) <- full_nf[ids,,drop=FALSE]
  fitted <- intercept_vst(dds); dds<-fitted$dds; vsd<-fitted$vsd
  v <- assay(vsd); norm <- counts(dds,normalized=TRUE)
  stopifnot(all(is.finite(v)),all(is.finite(norm)),all(norm>=0),identical(dimnames(v),dimnames(norm)))
  dest <- file.path(run,'results',mode);dir.create(dest,recursive=TRUE)
  write_matrix(v,file.path(dest,'VST.tsv.gz'));write_matrix(norm,file.path(dest,'normalized_counts.tsv.gz'));write_matrix(normalizationFactors(dds),file.path(dest,'normalization_factors.tsv.gz'))
  rounded <- counts(dds);delta<-abs(rounded-counts[ids,,drop=FALSE])
  stopifnot(max(delta)<=0.50000001)
  # Filtering affects visualization only; all candidate rows remain exported.
  eligible <- rowSums(rounded>=10)>=4
  vars <- apply(v,1,var); eligible<-eligible & is.finite(vars) & vars>0
  stopifnot(sum(eligible)>=500)
  chosen <- which(eligible)[order(-vars[eligible],rownames(v)[eligible],method='radix')][1:500]
  old <- read.delim(file.path(run,'inputs',paste0(mode,'_old_features.tsv')),check.names=FALSE)
  matched <- match(old$transcript_id[old$used_in_PCA=='true'],rownames(v));stopifnot(length(matched)==500L,!anyNA(matched),!anyDuplicated(matched))
  stat<-list(transcripts=nrow(v),features_passing_count_QC_filter=sum(eligible),normalization_reference='all 35681 inclusive candidates, with original effective-length normalization',labels_used_for_fit=FALSE,api_blind_argument_after_intercept_fit=FALSE,native_blind_TRUE_equivalence_selftest_passed=TRUE,design='~1',requested_fit_type='parametric',actual_fit_type=attr(dispersionFunction(dds),'fitType'),rounded_adapter_max_abs_difference=max(delta),rounded_adapter_changed_entries=sum(delta>0),views=list())
  for(view in c('top500','matched500')) {
    ii <- if(view=='top500')chosen else matched
    pc <- prcomp(t(v[ii,,drop=FALSE]),center=TRUE,scale.=FALSE)
    variance <- pc$sdev^2/sum(pc$sdev^2)
    write_table(data.frame(sample_id=rownames(pc$x),pc$x,check.names=FALSE),file.path(dest,paste0(view,'_scores.tsv')))
    write_table(data.frame(transcript_id=rownames(pc$rotation),pc$rotation,check.names=FALSE),file.path(dest,paste0(view,'_loadings.tsv')))
    write_table(data.frame(component=paste0('PC',seq_along(variance)),variance_explained=variance),file.path(dest,paste0(view,'_variance.tsv')))
    write_table(data.frame(transcript_id=rownames(v)[ii],VST_variance=vars[ii]),file.path(dest,paste0(view,'_features.tsv')))
    stat$views[[view]] <- list(features=length(ii),variance_explained=variance[1:4])
    # Signs are coordinate conventions, not up/down regulation.
    for(k in 1:4) {
      loading<-pc$rotation[,k]; ord<-order(-abs(loading),names(loading),method='radix')
      write_table(data.frame(transcript_id=names(loading)[ord],rank=seq_along(ord),loading=loading[ord],squared_loading_contribution=loading[ord]^2),file.path(dest,paste0(view,'_PC',k,'_ranked_drivers.tsv')))
    }
  }
  corrs<-cor(v[eligible,,drop=FALSE]);write_table(data.frame(sample_id=rownames(corrs),corrs,check.names=FALSE),file.path(dest,'sample_correlations.tsv'))
  write_table(data.frame(transcript_id=rownames(v),eligible_for_count_QC=eligible,VST_variance=vars),file.path(dest,'visualization_filter.tsv'))
  saveRDS(list(dds=dds,vsd=vsd),file.path(dest,'DESeq2_VST_objects.rds'),compress=TRUE)
  all_stats[[mode]]<-stat
}
writeLines(capture.output(sessionInfo()),file.path(run,'results','R_sessionInfo.txt'))
writeLines(capture.output(DESeqDataSetFromTximport),file.path(run,'results','DESeqDataSetFromTximport_installed_source.txt'))
write_json(list(status='transformation_and_PCA_complete',DESeq2_version=as.character(packageVersion('DESeq2')),R_version=R.version.string,tximport_package_invoked=FALSE,import='Exact native Salmon count/TPM/EffectiveLength columns passed as a tximport-compatible list to DESeqDataSetFromTximport; package rounds its internal derived object; original estimates retained unchanged.',normalization_scope='inclusive candidate resource; shared factors for conservative sensitivity view',sets=all_stats,DE_test_performed=FALSE,sample_labels_changed=FALSE),file.path(run,'results','R_summary.json'),pretty=TRUE,auto_unbox=TRUE,digits=17)
