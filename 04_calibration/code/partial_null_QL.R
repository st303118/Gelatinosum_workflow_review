args<-commandArgs(trailingOnly=TRUE);stopifnot(length(args)==1L)
suppressPackageStartupMessages(library(DESeq2));suppressPackageStartupMessages(library(BiocParallel));suppressPackageStartupMessages(library(edgeR));suppressPackageStartupMessages(library(jsonlite));options(stringsAsFactors=FALSE,digits=17)
p<-read_json(args[1],simplifyVector=TRUE);source(p$methods_source);x<-readRDS(p$simulation_inputs)
stopifnot(as.character(packageVersion('edgeR'))=='4.10.7',all(Sys.getenv(c('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'))=='1'))
task<-as.integer(Sys.getenv('SLURM_ARRAY_TASK_ID'));stopifnot(task>=0L,task<10L);out<-file.path(p$partial_run,sprintf('task_%02d',task));stopifnot(!dir.exists(out));dir.create(out,recursive=TRUE)
write_json(list(task=task,job_id=Sys.getenv('SLURM_JOB_ID')),file.path(out,'start.json'),pretty=TRUE,auto_unbox=TRUE)
metrics<-list();candidates<-list();timing<-list()
for(rep in seq.int(task*10+1L,task*10+10L)){
 seed<-as.integer(7032026+rep);set.seed(seed);effects<-x$background
 directions<-ifelse((seq_len(nrow(x$panel))+rep)%%2L,1,-1);effects[x$candidate_index,'H']<-directions
 mu<-x$nf*x$q*2^effects[,as.character(x$meta$condition),drop=FALSE]
 ct<-matrix(rnbinom(length(mu),mu=as.vector(mu),size=1/rep(x$alpha,12)),nrow(mu),12,dimnames=dimnames(mu));storage.mode(ct)<-'integer'
 d<-DESeqDataSetFromMatrix(ct,x$meta,~condition);assays(d)[['avgTxLength']]<-x$lengths;d<-estimateSizeFactors(d,type='ratio');nf<-normalizationFactors(d);keep<-rowSums(ct>=10)>=4L
 started<-proc.time()[['elapsed']];q<-ql_tables(ct[keep,,drop=FALSE],nf[keep,,drop=FALSE],x$meta)
 for(c in names(contrasts_fixed)){
  pair<-contrasts_fixed[[c]];truth<-effects[,pair[1]]-effects[,pair[2]];z<-q$tables[[c]];sig<-!is.na(z$padj)&z$padj<.05
  called<-rownames(z)[sig];is_null<-truth[match(called,x$ids)]==0
  metrics[[length(metrics)+1L]]<-data.frame(scenario_id='base_H_2',replicate=rep,seed=seed,contrast=c,method='edgeR_QL',eligible=sum(keep),true_alternatives=sum(truth!=0),discoveries=sum(sig),false_discoveries=sum(is_null),FDP=if(sum(sig))sum(is_null)/sum(sig)else 0)
  j<-match(x$panel$transcript_id,z$transcript_id);valid<-!is.na(j);pa<-pv<-fc<-rep(NA_real_,nrow(x$panel));pa[valid]<-z$padj[j[valid]];pv[valid]<-z$PValue[j[valid]];fc[valid]<-z$logFC[j[valid]]
  candidates[[length(candidates)+1L]]<-data.frame(scenario_id='base_H_2',replicate=rep,seed=seed,contrast=c,transcript_id=x$panel$transcript_id,true_log2FC=truth[x$candidate_index],QL_log2FoldChange=fc,pvalue=pv,padj=pa,count_filter_pass=keep[x$candidate_index],detected=!is.na(pa)&pa<.05,correct_direction_detection=!is.na(pa)&pa<.05&sign(fc)==sign(truth[x$candidate_index])&truth[x$candidate_index]!=0)
 }
 timing[[length(timing)+1L]]<-data.frame(replicate=rep,seconds=proc.time()[['elapsed']]-started)
 # Persist every complete replicate so recovery can preserve finished work.
 write_tsv(metrics[[length(metrics)-2L]],file.path(out,sprintf('rep_%03d_H_vs_M.tsv',rep)))
 write_tsv(metrics[[length(metrics)-1L]],file.path(out,sprintf('rep_%03d_L_vs_M.tsv',rep)))
 write_tsv(metrics[[length(metrics)]],file.path(out,sprintf('rep_%03d_H_vs_L.tsv',rep)))
 write_json(list(completed=rep-task*10,total=10,last_seed=seed),file.path(out,'progress.json'),auto_unbox=TRUE,pretty=TRUE)
}
write_tsv(do.call(rbind,metrics),file.path(out,'partial_null_metrics.tsv'));write_tsv(do.call(rbind,candidates),file.path(out,'candidate_detection.tsv.gz'));write_tsv(do.call(rbind,timing),file.path(out,'timing.tsv'));writeLines(capture.output(sessionInfo()),file.path(out,'R_sessionInfo.txt'))
write_json(list(status='complete',mode='partial',task=task,job_id=Sys.getenv('SLURM_JOB_ID'),replicates=10,prior_fixed_scenario='base_H_2',original_results_modified=FALSE),file.path(out,'completion.json'),auto_unbox=TRUE,pretty=TRUE)
