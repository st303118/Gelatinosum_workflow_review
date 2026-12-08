args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==3L)
suppressPackageStartupMessages(library(DESeq2))
suppressPackageStartupMessages(library(BiocParallel))
suppressPackageStartupMessages(library(jsonlite))
options(stringsAsFactors=FALSE,digits=17)
plan <- read_json(args[1],simplifyVector=TRUE)
mode <- args[2]; task <- as.integer(args[3])
stopifnot(as.character(getRversion())=='4.5.3',as.character(packageVersion('DESeq2'))=='1.50.2',
          as.character(packageVersion('BiocParallel'))=='1.44.0',
          all(Sys.getenv(c('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'))=='1'))
write_json_new <- function(x,path) {
  stopifnot(!file.exists(path))
  write_json(x,path,auto_unbox=TRUE,pretty=TRUE,digits=17,na='null')
}
write_table <- function(x,path) {
  con <- gzfile(path,'wt'); on.exit(close(con))
  write.table(x,con,sep='\t',quote=FALSE,row.names=FALSE,na='')
}
matrix_input <- function(path) {
  x<-read.delim(path,check.names=FALSE);stopifnot(!anyDuplicated(x[[1]]))
  m<-as.matrix(x[,-1,drop=FALSE]);storage.mode(m)<-'double';rownames(m)<-x[[1]];m
}
build_dds <- function(ct,lengths,meta) {
  d<-DESeqDataSetFromMatrix(ct,meta,~condition)
  assays(d)[['avgTxLength']]<-lengths
  estimateSizeFactors(d,type='ratio')
}
fixtures <- function() {
  # Known distribution and count-filter boundary checks, separate from simulation results.
  set.seed(774129); x<-rnbinom(200000,mu=50,size=2)
  stopifnot(abs(mean(x)-50)<1,abs(var(x)-(50+.5*50^2))<.05*(50+.5*50^2))
  test<-matrix(0L,3,12);test[1,1:4]<-10L;test[2,1:3]<-10L;test[3,]<-9L
  stopifnot(identical(rowSums(test>=10)>=4,c(TRUE,FALSE,FALSE)))
  # The direct count/length constructor must match the native importer's factors.
  set.seed(823177); ct<-matrix(rnbinom(1200,mu=100,size=10),100,12,
    dimnames=list(paste0('g',1:100),paste0('s',1:12)))
  el<-matrix(runif(1200,200,1500),100,12,dimnames=dimnames(ct))
  meta<-data.frame(condition=factor(rep(c('M','L','H'),each=4),levels=c('M','L','H')),row.names=colnames(ct))
  a<-build_dds(ct,el,meta)
  b<-DESeqDataSetFromTximport(list(counts=ct,abundance=ct,length=el,countsFromAbundance='no'),meta,~condition)
  b<-estimateSizeFactors(b,type='ratio')
  stopifnot(identical(counts(a),counts(b)),identical(normalizationFactors(a),normalizationFactors(b)))
  # Large, independently defined effects must retain their sign through the real model.
  set.seed(123491); mu<-matrix(rep(seq(50,1000,length.out=500),12),500,12)
  mu[1:20,9:12]<-mu[1:20,9:12]*16
  y<-matrix(rnbinom(length(mu),mu=mu,size=20),500,12,dimnames=list(paste0('f',1:500),colnames(ct)))
  d<-DESeq(DESeqDataSetFromMatrix(y,meta,~condition),quiet=TRUE,minReplicatesForReplace=Inf)
  z<-results(d,contrast=c('condition','H','M'),alpha=.05)
  rev<-results(d,contrast=c('condition','M','H'),alpha=.05)
  stopifnot(all(z$log2FoldChange[1:20]>0),sum(z$padj[1:20]<.05,na.rm=TRUE)>=18,
    max(abs(z$log2FoldChange+rev$log2FoldChange),na.rm=TRUE)<1e-8,
    max(abs(z$pvalue-rev$pvalue),na.rm=TRUE)<1e-10)
  list(status='passed',NB_mean_variance=TRUE,count_filter_boundary=TRUE,
       native_importer_parity=TRUE,known_direction_and_reverse_contrast=TRUE)
}

if(mode=='prepare') {
  out<-plan$prepare_run;stopifnot(!dir.exists(out));dir.create(out,recursive=TRUE)
  write_json_new(fixtures(),file.path(out,'fixtures.json'))
  upstream<-readRDS(plan$upstream_rds)$dds; fitted<-readRDS(plan$original_fitted_rds)
  meta<-read.delim(plan$metadata,check.names=FALSE)
  meta$condition<-factor(meta$condition,levels=c('M','L','H'));rownames(meta)<-meta$sample_id
  panel<-read.delim(plan$candidate_panel,check.names=FALSE)
  ct<-counts(upstream);nf<-normalizationFactors(upstream);el<-assays(upstream)[['avgTxLength']]
  stopifnot(nrow(ct)==35681L,nrow(fitted)==16636L,nrow(panel)==15L,!anyDuplicated(panel$transcript_id),
    identical(colnames(ct),meta$sample_id),all(table(meta$condition)==4L),
    identical(dimnames(nf),dimnames(ct)),identical(dimnames(el),dimnames(ct)),
    identical(rownames(fitted),rownames(ct)[rowSums(ct>=10)>=4L]),all(panel$transcript_id%in%rownames(ct)),
    identical(normalizationFactors(fitted),nf[rownames(fitted),,drop=FALSE]),all(is.finite(el)),all(el>0))
  q<-rowMeans(ct/nf)
  alpha<-rep(NA_real_,nrow(ct));names(alpha)<-rownames(ct)
  alpha[rownames(fitted)]<-dispersions(fitted)
  source<-ifelse(is.na(alpha),'fitted_mean_dispersion_trend','condition_aware_MAP')
  missing<-is.na(alpha)&q>0
  alpha[missing]<-dispersionFunction(fitted)(q[missing])
  alpha[q==0]<-1;source[q==0]<-'zero_mean_always_zero_counts'
  stopifnot(all(is.finite(q)),all(q>=0),all(is.finite(alpha)),all(alpha>0))
  candidate_index<-match(panel$transcript_id,rownames(ct))
  stopifnot(sum(panel$transcript_id%in%rownames(fitted))==13L)
  # Fixed sparse background, independent of observed effects or significance.
  set.seed(plan$background_seed)
  eligible<-setdiff(rownames(fitted),panel$transcript_id)
  background_ids<-sample(eligible,floor(.02*nrow(fitted)))
  background<-matrix(0,nrow(ct),3,dimnames=list(rownames(ct),c('M','L','H')))
  for(k in seq_along(background_ids)) {
    condition<-if(k%%2L)'H' else 'L';direction<-if((k%/%2L)%%2L)1 else -1
    background[background_ids[k],condition]<-direction*2
  }
  candidate_parameters<-data.frame(panel,original_mean_normalized=q[candidate_index],
    generation_dispersion=alpha[candidate_index],dispersion_source=source[candidate_index],
    original_count_filter_pass=panel$transcript_id%in%rownames(fitted))
  write.table(candidate_parameters,file.path(out,'candidate_parameters.tsv'),sep='\t',row.names=FALSE,quote=FALSE)
  saveRDS(list(q=q,alpha=alpha,nf=nf,lengths=el,meta=meta,panel=candidate_parameters,
    candidate_index=candidate_index,background=background,background_ids=background_ids,
    ids=rownames(ct),dispersion_source=source),file.path(out,'simulation_inputs.rds'))
  writeLines(capture.output(sessionInfo()),file.path(out,'R_sessionInfo.txt'))
  write_json_new(list(status='passed',schema='nuclear_antenna_power_preparation_v1',
    main_members=nrow(ct),original_fitted=nrow(fitted),candidate_transcripts=nrow(panel),
    candidates_with_MAP_dispersion=13L,candidates_with_trend_dispersion=2L,
    nuisance_imputed=sum(missing),background_nonnull_transcripts=length(background_ids),
    original_results_modified=FALSE),file.path(out,'completion.json'))
  quit(status=0)
}

x<-readRDS(plan$simulation_inputs)
workers<-if(mode=='pilot')c(1L,4L)[task+1L]else as.integer(plan$workers)
stopifnot(workers%in%c(1L,4L))
bp<-if(workers==1L)SerialParam()else MulticoreParam(workers=workers,progressbar=FALSE)
if(mode=='pilot') {
  out<-file.path(plan$pilot_run,paste0('workers_',workers))
  jobs<-data.frame(scenario_id=c('null','base_H_2','base_L_2','base_H_4'),replicate=c(1L,1L,2L,2L))
} else {
  stopifnot(mode=='full',task>=0L,task<nrow(plan$tasks))
  selected<-plan$tasks[task+1L,]
  jobs<-data.frame(scenario_id=selected$scenario_id,replicate=seq.int(selected$first_rep,selected$last_rep))
  out<-file.path(plan$full_run,sprintf('task_%03d',task))
}
stopifnot(!dir.exists(out));dir.create(out,recursive=TRUE)
write_json_new(list(mode=mode,task=task,workers=workers,job_id=Sys.getenv('SLURM_JOB_ID')),
               file.path(out,'start.json'))
candidate_rows<-list(); metric_rows<-list();errors<-list();timings<-list()
contrasts<-list(H_vs_M=c('H','M'),L_vs_M=c('L','M'),H_vs_L=c('H','L'))
for(k in seq_len(nrow(jobs))) {
  scenario_id<-jobs$scenario_id[k];rep<-jobs$replicate[k]
  s<-plan$scenarios[match(scenario_id,plan$scenarios$scenario_id),]
  stopifnot(nrow(s)==1L)
  seed<-as.integer(plan$simulation_seed+s$scenario_index*10000L+rep)
  set.seed(seed)
  effects<-if(s$background_fraction>0)x$background else x$background*0
  # Every candidate receives each direction equally often, without selecting favorable effects.
  directions<-ifelse((seq_len(nrow(x$panel))+rep)%%2L,1,-1)
  if(s$fold_change>1)effects[x$candidate_index,s$shift_condition]<-directions*log2(s$fold_change)
  mu<-x$nf*x$q*s$depth_multiplier*2^effects[,as.character(x$meta$condition),drop=FALSE]
  ct<-matrix(rnbinom(length(mu),mu=as.vector(mu),size=1/rep(x$alpha*s$dispersion_multiplier,12)),
             nrow(mu),12,dimnames=dimnames(mu))
  stopifnot(all(is.finite(ct)),all(ct>=0),all(ct<=.Machine$integer.max))
  storage.mode(ct)<-'integer'
  if(mode=='pilot')saveRDS(ct,file.path(out,paste0(scenario_id,'_',rep,'.counts.rds')))
  started<-proc.time()[['elapsed']]
  result<-tryCatch({
    imported<-build_dds(ct,x$lengths,x$meta);nf<-normalizationFactors(imported)
    keep<-rowSums(ct>=10)>=4L
    stopifnot(sum(keep)>100L,all(is.finite(nf)),all(nf>0))
    fitted<-DESeqDataSetFromMatrix(ct[keep,,drop=FALSE],x$meta,~condition)
    normalizationFactors(fitted)<-nf[keep,,drop=FALSE]
    fitted<-DESeq(fitted,test='Wald',fitType='parametric',betaPrior=FALSE,
       minReplicatesForReplace=Inf,parallel=workers>1L,BPPARAM=bp,quiet=TRUE)
    if(!all(mcols(fitted)$betaConv))stop('At least one fitted transcript failed coefficient convergence.')
    local_candidates<-list();local_metrics<-list()
    for(label in names(contrasts)) {
      pair<-contrasts[[label]];a<-pair[1];b<-pair[2]
      z<-results(fitted,contrast=c('condition',a,b),alpha=.05,pAdjustMethod='BH',
                 independentFiltering=TRUE,cooksCutoff=TRUE)
      truth<-effects[,a]-effects[,b]
      observed<-rep(FALSE,length(x$ids));names(observed)<-x$ids
      observed[rownames(fitted)]<-!is.na(z$padj)&z$padj<.05
      true_de<-abs(truth)>0
      R<-sum(observed);V<-sum(observed&!true_de)
      local_metrics[[label]]<-data.frame(scenario_id=scenario_id,replicate=rep,seed=seed,
        contrast=label,fit_passed=TRUE,eligible=sum(keep),true_alternatives=sum(true_de),
        discoveries=R,false_discoveries=V,FDP=if(R)V/R else 0,
        any_false_discovery=V>0,converged=TRUE,actual_dispersion_fit=attr(dispersionFunction(fitted),'fitType'))
      tab<-data.frame(scenario_id=scenario_id,replicate=rep,seed=seed,contrast=label,
        transcript_id=x$panel$transcript_id,true_log2FC=truth[x$candidate_index],
        fold_change=s$fold_change,shift_condition=s$shift_condition,
        depth_multiplier=s$depth_multiplier,dispersion_multiplier=s$dispersion_multiplier,
        fit_passed=TRUE,count_filter_pass=keep[x$candidate_index])
      for(column in c('baseMean','log2FoldChange','lfcSE','stat','pvalue','padj')) {
        tab[[column]]<-NA_real_;j<-match(tab$transcript_id,rownames(fitted));valid<-!is.na(j)
        tab[valid,column]<-as.data.frame(z)[j[valid],column]
      }
      tab$status<-ifelse(!tab$count_filter_pass,'low_count_prefilter',ifelse(is.na(tab$pvalue),
        'pvalue_unavailable',ifelse(is.na(tab$padj),'independent_filtered','tested_with_padj')))
      tab$detected<-!is.na(tab$padj)&tab$padj<.05
      tab$correct_direction_detection<-tab$detected&sign(tab$log2FoldChange)==sign(tab$true_log2FC)&tab$true_log2FC!=0
      local_candidates[[label]]<-tab
    }
    list(candidates=do.call(rbind,local_candidates),metrics=do.call(rbind,local_metrics))
  },error=function(e)e)
  elapsed<-proc.time()[['elapsed']]-started
  timings[[k]]<-data.frame(scenario_id=scenario_id,replicate=rep,workers=workers,seconds=elapsed)
  if(inherits(result,'error')) {
    errors[[length(errors)+1L]]<-list(scenario_id=scenario_id,replicate=rep,seed=seed,error=conditionMessage(result))
    for(label in names(contrasts)) {
      pair<-contrasts[[label]];truth<-effects[,pair[1]]-effects[,pair[2]]
      tab<-data.frame(scenario_id=scenario_id,replicate=rep,seed=seed,contrast=label,
        transcript_id=x$panel$transcript_id,true_log2FC=truth[x$candidate_index],fold_change=s$fold_change,
        shift_condition=s$shift_condition,depth_multiplier=s$depth_multiplier,
        dispersion_multiplier=s$dispersion_multiplier,fit_passed=FALSE,
        count_filter_pass=rowSums(ct[x$candidate_index,,drop=FALSE]>=10)>=4L)
      for(column in c('baseMean','log2FoldChange','lfcSE','stat','pvalue','padj'))tab[[column]]<-NA_real_
      tab$status<-'fit_failed';tab$detected<-FALSE;tab$correct_direction_detection<-FALSE
      candidate_rows[[length(candidate_rows)+1L]]<-tab
      metric_rows[[length(metric_rows)+1L]]<-data.frame(scenario_id=scenario_id,replicate=rep,
        seed=seed,contrast=label,fit_passed=FALSE,eligible=NA_integer_,true_alternatives=sum(abs(truth)>0),
        discoveries=NA_integer_,false_discoveries=NA_integer_,FDP=NA_real_,
        any_false_discovery=NA,converged=FALSE,actual_dispersion_fit=NA_character_)
    }
  } else {
    candidate_rows[[length(candidate_rows)+1L]]<-result$candidates
    metric_rows[[length(metric_rows)+1L]]<-result$metrics
  }
  write_json(list(completed_datasets=k,total_datasets=nrow(jobs),last_scenario=scenario_id,
    last_replicate=rep,last_elapsed_seconds=elapsed,failed_datasets=length(errors)),
    file.path(out,'progress.json'),auto_unbox=TRUE,pretty=TRUE)
  rm(ct,mu,result);if(exists('fitted'))rm(fitted);if(exists('imported'))rm(imported);gc()
}
write_table(do.call(rbind,candidate_rows),file.path(out,'candidate_trials.tsv.gz'))
write_table(do.call(rbind,metric_rows),file.path(out,'trial_metrics.tsv.gz'))
write.table(do.call(rbind,timings),file.path(out,'timing.tsv'),sep='\t',row.names=FALSE,quote=FALSE)
write_json_new(errors,file.path(out,'errors.json'))
writeLines(capture.output(sessionInfo()),file.path(out,'R_sessionInfo.txt'))
write_json_new(list(schema='nuclear_antenna_detection_simulation_v1',status='complete',
  mode=mode,task=task,workers=workers,job_id=Sys.getenv('SLURM_JOB_ID'),datasets=nrow(jobs),
  failed_datasets=length(errors),candidate_records=nrow(do.call(rbind,candidate_rows)),
  methods_unchanged=TRUE,original_results_modified=FALSE),file.path(out,'completion.json'))
