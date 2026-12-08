args<-commandArgs(trailingOnly=TRUE);stopifnot(length(args)==2L)
suppressPackageStartupMessages(library(DESeq2));suppressPackageStartupMessages(library(BiocParallel));suppressPackageStartupMessages(library(edgeR));suppressPackageStartupMessages(library(jsonlite))
options(stringsAsFactors=FALSE,digits=17)
p<-jsonlite::read_json(args[1],simplifyVector=TRUE);mode<-args[2];task<-as.integer(Sys.getenv('SLURM_ARRAY_TASK_ID','0'))
stopifnot(as.character(getRversion())=='4.5.3',as.character(packageVersion('DESeq2'))=='1.50.2',as.character(packageVersion('edgeR'))=='4.10.7',all(Sys.getenv(c('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'))=='1'))
source(p$methods_source)
out<-if(mode=='readiness')p$readiness_run else file.path(p$run_root,mode)
if(mode%in%c('loo','null'))out<-file.path(out,sprintf('task_%02d',task))
stopifnot(!file.exists(out));dir.create(out,recursive=TRUE)
jsonlite::write_json(list(mode=mode,task=task,job_id=Sys.getenv('SLURM_JOB_ID')),file.path(out,'start.json'),auto_unbox=TRUE,pretty=TRUE)
if(mode=='readiness'){
 f<-fixtures();writeLines(capture.output(sessionInfo()),file.path(out,'R_sessionInfo.txt'))
 jsonlite::write_json(list(status='passed',fixtures=f,job_id=Sys.getenv('SLURM_JOB_ID'),mode=mode),file.path(out,'completion.json'),auto_unbox=TRUE,pretty=TRUE);quit(status=0)
}
readiness<-jsonlite::read_json(p$readiness_completion,simplifyVector=TRUE);stopifnot(readiness$status=='passed')
orig<-readRDS(p$original_fitted_rds);meta<-read.delim(p$metadata,check.names=FALSE);meta$condition<-factor(meta$condition,levels=c('M','L','H'));rownames(meta)<-meta$sample_id
ct<-DESeq2::counts(orig);nf<-DESeq2::normalizationFactors(orig)
stopifnot(nrow(ct)==16636L,ncol(ct)==12L,identical(colnames(ct),meta$sample_id),all(table(meta$condition)==4L),all(rowSums(ct>=10)>=4L),identical(as.character(orig$condition),as.character(meta$condition)))
if(mode=='real'){
 wt<-wald_tables(orig);lt<-lrt_tables(orig,meta);q<-ql_tables(ct,nf,meta)
 counts<-vapply(wt,function(z)sum(z$padj<.05,na.rm=TRUE),1L);stopifnot(identical(unname(counts),c(161L,37L,144L)))
 ids<-unique(unlist(lapply(wt,function(z)z$transcript_id[!is.na(z$padj)&z$padj<.05])));stopifnot(length(ids)==283L)
 for(c in names(contrasts_fixed)){
  write_tsv(wt[[c]],file.path(out,paste0(c,'.original_Wald.tsv.gz')));write_tsv(lt[[c]],file.path(out,paste0(c,'.DESeq2_LRT.tsv.gz')));write_tsv(q$tables[[c]],file.path(out,paste0(c,'.edgeR_QL.tsv.gz')))
 }
 a<-counts_features(ct,nf,meta);a$original_MAP_dispersion<-dispersions(orig);a$original_gene_wise_dispersion<-mcols(orig)$dispGeneEst;a$original_dispersion_trend<-mcols(orig)$dispFit;a$max_Cooks<-mcols(orig)$maxCooks
 a$originally_significant_any<-a$transcript_id%in%ids
 write_tsv(a,file.path(out,'count_and_dispersion_features.tsv.gz'))
 write_tsv(data.frame(transcript_id=rownames(ct),ct,check.names=FALSE),file.path(out,'eligible_rounded_counts.tsv.gz'))
 write_tsv(data.frame(transcript_id=ids),file.path(out,'original_283_ids.tsv'))
 jsonlite::write_json(list(status='complete',mode=mode,job_id=Sys.getenv('SLURM_JOB_ID'),eligible=nrow(ct),original_unique=length(ids),original_counts=counts,edgeR_offset_global_shift=q$offset_global_shift,original_results_modified=FALSE),file.path(out,'completion.json'),auto_unbox=TRUE,pretty=TRUE)
} else if(mode=='loo'){
 stopifnot(task>=0L,task<12L);removed<-meta$sample_id[task+1L];keep<-seq_len(12)!=task+1L
 d<-fit_wald(ct[,keep,drop=FALSE],nf[,keep,drop=FALSE],meta[keep,,drop=FALSE]);wt<-wald_tables(d)
 for(c in names(contrasts_fixed))write_tsv(wt[[c]],file.path(out,paste0(c,'.DESeq2_Wald.tsv.gz')))
 full_offset<-as.matrix(edgeR::scaleOffset(edgeR::DGEList(ct),log(nf))$offset)
 q<-ql_tables(ct[,keep,drop=FALSE],nf[,keep,drop=FALSE],meta[keep,,drop=FALSE],fixed_offset=full_offset[,keep,drop=FALSE])
 for(c in names(contrasts_fixed))write_tsv(q$tables[[c]],file.path(out,paste0(c,'.edgeR_QL.tsv.gz')))
 jsonlite::write_json(list(status='complete',mode=mode,job_id=Sys.getenv('SLURM_JOB_ID'),task=task,removed_sample=removed,fixed_eligible=16636L,beta_convergence_failures=sum(!mcols(d)$betaConv),fixed_full_data_factors=TRUE,original_results_modified=FALSE),file.path(out,'completion.json'),auto_unbox=TRUE,pretty=TRUE)
} else if(mode=='null'){
 stopifnot(task>=0L,task<10L);x<-readRDS(p$simulation_inputs);metrics<-list();hits<-list();summaries<-list()
 for(rep in seq.int(task*10+1L,task*10+10L)){
  seed<-as.integer(7012026+rep);set.seed(seed);mu<-x$nf*x$q
  sim<-matrix(rnbinom(length(mu),mu=as.vector(mu),size=1/rep(x$alpha,12)),nrow(mu),12,dimnames=dimnames(mu));storage.mode(sim)<-'integer'
  imported<-DESeqDataSetFromMatrix(sim,meta,~condition);assays(imported)[['avgTxLength']]<-x$lengths;imported<-estimateSizeFactors(imported,type='ratio');newNF<-normalizationFactors(imported);eligible<-rowSums(sim>=10)>=4L
  d<-fit_wald(sim[eligible,,drop=FALSE],newNF[eligible,,drop=FALSE],meta);wt<-wald_tables(d);lt<-lrt_tables(d,meta);q<-ql_tables(sim[eligible,,drop=FALSE],newNF[eligible,,drop=FALSE],meta)
  stopifnot(all(mcols(d)$betaConv))
  feature<-counts_features(sim[eligible,,drop=FALSE],newNF[eligible,,drop=FALSE],meta);feature$generation_dispersion<-x$alpha[eligible];feature$estimated_DESeq2_dispersion<-dispersions(d);feature$generation_mean<-x$q[eligible];feature$generation_dispersion_source<-x$dispersion_source[eligible]
  for(c in names(contrasts_fixed)){
   methods<-list(original_Wald=wt[[c]],DESeq2_LRT=lt[[c]],edgeR_QL=q$tables[[c]])
   for(method in names(methods)){
    z<-methods[[method]];sig<-!is.na(z$padj)&z$padj<.05
    metrics[[length(metrics)+1L]]<-data.frame(replicate=rep,seed=seed,contrast=c,method=method,eligible=sum(eligible),false_discoveries=sum(sig),any_false_discovery=any(sig),fit_convergence_failures=sum(!mcols(d)$betaConv))
    # Keep every false discovery with its count/dispersion evidence; do not select favorable genes.
    if(any(sig)){
     j<-match(z$transcript_id[sig],feature$transcript_id)
     h<-data.frame(replicate=rep,seed=seed,contrast=c,method=method,feature[j,,drop=FALSE]);h$pvalue<-if(method=='edgeR_QL')z$PValue[sig]else z$pvalue[sig];h$padj<-z$padj[sig];h$log2FoldChange<-if(method=='edgeR_QL')z$logFC[sig]else z$log2FoldChange[sig]
     hits[[length(hits)+1L]]<-h
    }
   }
  }
  summaries[[length(summaries)+1L]]<-data.frame(replicate=rep,eligible=sum(eligible),median_generation_dispersion=median(x$alpha[eligible]),median_estimated_dispersion=median(dispersions(d)),zero_in_any_group=sum(feature$M_nonzero_samples==0|feature$L_nonzero_samples==0|feature$H_nonzero_samples==0))
  write_json(list(completed_replicates=rep-task*10,total_replicates=10,last_seed=seed),file.path(out,'progress.json'),auto_unbox=TRUE,pretty=TRUE)
 }
 write_tsv(do.call(rbind,metrics),file.path(out,'null_metrics.tsv'));write_tsv(do.call(rbind,hits),file.path(out,'all_false_discovery_evidence.tsv.gz'));write_tsv(do.call(rbind,summaries),file.path(out,'null_dataset_features.tsv'))
 jsonlite::write_json(list(status='complete',mode=mode,job_id=Sys.getenv('SLURM_JOB_ID'),task=task,replicates=10,methods=c('original_Wald','DESeq2_LRT','edgeR_QL'),original_results_modified=FALSE),file.path(out,'completion.json'),auto_unbox=TRUE,pretty=TRUE)
} else stop('Unknown analysis mode')
writeLines(capture.output(sessionInfo()),file.path(out,'R_sessionInfo.txt'))
