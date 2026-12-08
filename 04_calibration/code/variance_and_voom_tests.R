a<-commandArgs(TRUE);suppressPackageStartupMessages(library(DESeq2));suppressPackageStartupMessages(library(BiocParallel));suppressPackageStartupMessages(library(edgeR));suppressPackageStartupMessages(library(limma));suppressPackageStartupMessages(library(jsonlite));p<-read_json(a[1],simplifyVector=TRUE);mode<-a[2];task<-as.integer(Sys.getenv('SLURM_ARRAY_TASK_ID','0'));x<-readRDS(p$simulation_inputs);source(p$methods_source)
stopifnot(as.character(packageVersion('DESeq2'))=='1.50.2',as.character(packageVersion('edgeR'))=='4.10.7',as.character(packageVersion('limma'))=='3.68.5')
out<-p$run;if(mode%in%c('control','validation'))out<-file.path(out,sprintf('task_%02d',task));stopifnot(!dir.exists(out));dir.create(out,recursive=TRUE)
write<-function(z,n)write_tsv(z,file.path(out,n))
gen<-function(rep,partial=FALSE){set.seed(if(partial)7032026L+rep else 7012026L+rep);effects<-x$background*0
 if(partial){effects<-x$background;directions<-ifelse((seq_len(nrow(x$panel))+rep)%%2L,1,-1);effects[x$candidate_index,'H']<-directions}
 mu<-x$nf*x$q*2^effects[,as.character(x$meta$condition),drop=FALSE]
 y<-matrix(rnbinom(length(mu),mu=as.vector(mu),size=1/rep(x$alpha,12)),nrow(mu),12,dimnames=dimnames(mu));storage.mode(y)<-'integer';list(ct=y,effects=effects)}
import<-function(ct){d<-DESeqDataSetFromMatrix(ct,x$meta,~condition);assays(d)[['avgTxLength']]<-x$lengths;d<-estimateSizeFactors(d,type='ratio');normalizationFactors(d)}
voom_fit<-function(ct,nf,meta){stopifnot(max(abs(rowMeans(log(nf))))<1e-10);des<-model.matrix(~0+condition,meta);colnames(des)<-levels(meta$condition)
 # edgeR4.10.7 centers supplied offsets and then ADDS lib.size. Use a constant library
 # size to preserve the full existing relative offsets, avoiding double depth scaling.
 L<-1e6;fit<-edgeR::voomLmFit(ct,des,lib.size=rep(L,ncol(ct)),offset=log(nf),sample.weights=FALSE,normalize.method='none',plot=FALSE,save.plot=TRUE)
 expected<-log2((ct+.5)/(nf*L+1)*1e6);stopifnot(max(abs(fit$EList$E-expected))<1e-8)
 C<-vapply(contrasts_fixed,function(pair){v<-rep(0,ncol(des));names(v)<-colnames(des);v[pair[1]]<-1;v[pair[2]]<--1;v},rep(0,ncol(des)));rownames(C)<-colnames(des)
 fit<-limma::eBayes(limma::contrasts.fit(fit,C),robust=TRUE,trend=FALSE)
 tables<-lapply(seq_len(ncol(C)),function(j)data.frame(transcript_id=rownames(ct),log2FoldChange=fit$coefficients[,j],stat=fit$t[,j],pvalue=fit$p.value[,j],padj=p.adjust(fit$p.value[,j],'BH')));names(tables)<-names(contrasts_fixed);list(fit=fit,tables=tables)}
metric<-function(z,effects,label,variant,rep,eligible){pair<-contrasts_fixed[[label]];truth<-effects[,pair[1]]-effects[,pair[2]];i<-match(z$transcript_id,x$ids);called<-!is.na(z$padj)&z$padj<.05;V<-sum(called&truth[i]==0);R<-sum(called);data.frame(replicate=rep,contrast=label,method=variant,eligible=eligible,rejections=R,false=V,true=R-V,FDP=if(R)V/R else 0,any_false=V>0,true_eligible=sum(truth[i]!=0),raw_null_P001=sum(z$pvalue[truth[i]==0]<.001,na.rm=TRUE))}
if(mode=='readiness'){
 set.seed(614601);meta<-data.frame(condition=factor(rep(c('M','L','H'),each=4),levels=c('M','L','H')),row.names=paste0('s',1:12));nf<-matrix(exp(rnorm(12000,0,.3)),1000,12,dimnames=list(paste0('g',1:1000),rownames(meta)));nf<-nf/exp(rowMeans(log(nf)));mu<-nf*rep(seq(50,1000,length.out=1000),12);mu[1:30,meta$condition=='H']<-mu[1:30,meta$condition=='H']*16;y<-matrix(rnbinom(length(mu),mu=as.vector(mu),size=20),1000,12,dimnames=dimnames(mu));q<-voom_fit(y,nf,meta)
 stopifnot(sum(q$tables$H_vs_M$padj[1:30]<.05)>=28,all(q$tables$H_vs_M$log2FoldChange[1:30]>0),max(abs(q$fit$coefficients[,'H_vs_M']-q$tables$H_vs_M$log2FoldChange))<1e-12)
 # Numeric contrast reversal is algebraically checked on the same fitted covariance.
 revfit<-limma::eBayes(limma::contrasts.fit(limma::lmFit(log2((y+.5)/nf),model.matrix(~0+condition,meta)),c(1,0,-1)),robust=TRUE)
 fwd<-limma::eBayes(limma::contrasts.fit(limma::lmFit(log2((y+.5)/nf),model.matrix(~0+condition,meta)),c(-1,0,1)),robust=TRUE)
 stopifnot(max(abs(revfit$coefficients+fwd$coefficients))<1e-10,max(abs(revfit$p.value-fwd$p.value))<1e-12)
 # Confirm known-dispersion DESeq2 and one-df LRT APIs on a tiny real-fit object.
 d<-DESeqDataSetFromMatrix(y,meta,~condition);normalizationFactors(d)<-nf;dispersions(d)<-rep(.05,1000);d<-nbinomWaldTest(d,betaPrior=FALSE,quiet=TRUE);lt<-lrt_tables(d,meta);stopifnot(all(lt$H_vs_M$log2FoldChange[1:30]>0))
 write_json(list(status='passed',job_id=Sys.getenv('SLURM_JOB_ID'),offsets_and_log_expression_exact=TRUE,known_direction=TRUE,reverse_contrast=TRUE,known_dispersion_apis=TRUE),file.path(out,'completion.json'),auto_unbox=TRUE,pretty=TRUE);quit()
}
stopifnot(read_json(p$readiness_completion)$status=='passed')
if(mode=='control'){
 metrics<-list();params<-list()
 for(rep in seq.int(task*2+1,task*2+2)){
  g<-gen(rep);nf<-import(g$ct);keep<-rowSums(g$ct>=10)>=4L;ct<-g$ct[keep,,drop=FALSE];n<-nf[keep,,drop=FALSE];d<-fit_wald(ct,n,x$meta)
  params[[length(params)+1]]<-data.frame(replicate=rep,transcript_id=rownames(ct),true_alpha=x$alpha[keep],estimated_MAP=dispersions(d),gene_est=mcols(d)$dispGeneEst,trend=mcols(d)$dispFit,originally_fitted=x$dispersion_source[keep]=='condition_aware_MAP',new_prior_var=attr(dispersionFunction(d),'dispPriorVar'),new_log_residual_var=attr(dispersionFunction(d),'varLogDispEsts'))
  variants<-list(estimated_MAP=d)
  dd<-d;dispersions(dd)<-x$alpha[keep];variants$known_alpha<-nbinomWaldTest(dd,betaPrior=FALSE,quiet=TRUE)
  dd<-d;dispersions(dd)<-pmax(mcols(d)$dispGeneEst,1e-8);variants$unshrunk_gene_alpha<-nbinomWaldTest(dd,betaPrior=FALSE,quiet=TRUE)
  for(v in names(variants))for(label in names(contrasts_fixed)){
   z<-as.data.frame(results(variants[[v]],contrast=c('condition',contrasts_fixed[[label]]),independentFiltering=FALSE,cooksCutoff=FALSE));z$padj<-p.adjust(z$pvalue,'BH');z$transcript_id<-rownames(z)
   metrics[[length(metrics)+1]]<-metric(z,g$effects,label,v,rep,sum(keep))
  }
  for(label in names(contrasts_fixed)){
   full<-model.matrix(~condition,x$meta);reduced<-model.matrix(~factor(ifelse(x$meta$condition%in%contrasts_fixed[[label]],'pair','other')));l<-nbinomLRT(variants$known_alpha,full=full,reduced=reduced,quiet=TRUE)
   z<-as.data.frame(results(l,contrast=unname(full[which(x$meta$condition==contrasts_fixed[[label]][1])[1],]-full[which(x$meta$condition==contrasts_fixed[[label]][2])[1],]),independentFiltering=FALSE,cooksCutoff=FALSE));z$transcript_id<-rownames(z);z$padj<-p.adjust(z$pvalue,'BH');metrics[[length(metrics)+1]]<-metric(z,g$effects,label,'known_alpha_LRT',rep,sum(keep))
  }
 }
 write(do.call(rbind,metrics),'control_metrics.tsv');write(do.call(rbind,params),'control_parameters.tsv.gz')
}
if(mode=='validation'){
 metrics<-list()
 for(rep in seq.int(101+task*25,125+task*25))for(partial in c(FALSE,TRUE)){
  g<-gen(rep,partial);nf<-import(g$ct);keep<-rowSums(g$ct>=10)>=4L;q<-voom_fit(g$ct[keep,,drop=FALSE],nf[keep,,drop=FALSE],x$meta)
  for(label in names(contrasts_fixed)){z<-metric(q$tables[[label]],g$effects,label,'voom_robust',rep,sum(keep));z$scenario<-if(partial)'known_signal'else'all_null';metrics[[length(metrics)+1]]<-z}
 }
 write(do.call(rbind,metrics),'validation_metrics.tsv')
}
write_json(list(status='passed',job_id=Sys.getenv('SLURM_JOB_ID'),task=task,mode=mode,original_results_modified=FALSE),file.path(out,'completion.json'),auto_unbox=TRUE,pretty=TRUE)
