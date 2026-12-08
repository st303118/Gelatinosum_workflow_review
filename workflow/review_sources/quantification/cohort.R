a<-commandArgs(TRUE);suppressPackageStartupMessages(library(DESeq2));suppressPackageStartupMessages(library(matrixStats));suppressPackageStartupMessages(library(jsonlite));p<-read_json(a[1],simplifyVector=FALSE);out<-file.path(p$run_root,'cohort');stopifnot(!dir.exists(out));dir.create(out,recursive=TRUE)
write_tsv<-function(z,n){con<-if(grepl('gz$',n))gzfile(file.path(out,n),'wt')else file(file.path(out,n),'wt');on.exit(close(con));write.table(z,con,sep='\t',quote=FALSE,row.names=FALSE,na='')}
meta<-read.delim(p$metadata,check.names=FALSE);stopifnot(!anyDuplicated(meta$sample_id),all(table(meta$condition)==4L));mem<-read.delim(gzfile(p$membership),check.names=FALSE);ga<-read.delim(gzfile(p$group_annotations),check.names=FALSE);hit<-mem$Rhodophyta_hit==1;hid<-mem$transcript_id[hit];gid<-sort(unique(mem$assembly_group));stopifnot(length(hid)==35681L,length(gid)==29542L)
ga<-ga[match(gid,ga$assembly_group),];stopifnot(identical(ga$assembly_group,gid))
TX<-TV<-TCV<-matrix(NA_real_,length(hid),12,dimnames=list(hid,meta$sample_id));GC<-GF<-GV<-GCV<-CF<-matrix(NA_real_,length(gid),12,dimnames=list(gid,meta$sample_id));candidate<-mem$transcript_id[hit&(mem$original_nominal_DE==1|mem$nuclear_LHC_panel==1)];ci<-match(candidate,hid);cb<-list();sample_summaries<-list();cov_summaries<-list()
for(s in meta$sample_id){
 dr<-file.path(p$run_root,s);c<-read_json(file.path(dr,'completion.json'));stopifnot(c$status=='passed',c$sample_id==s,c$bootstrap_replicates==30L)
 z<-readRDS(file.path(dr,'audit_inputs.rds'));stopifnot(z$sample_id==s,identical(z$membership_ids,mem$transcript_id),identical(z$group_ids,gid));tr<-read.delim(gzfile(file.path(dr,'transcript_uncertainty.tsv.gz')),check.names=FALSE);gr<-read.delim(gzfile(file.path(dr,'group_uncertainty.tsv.gz')),check.names=FALSE);stopifnot(identical(tr$transcript_id,hid),identical(gr$assembly_group,gid))
 TX[,s]<-z$counts[hit];TV[,s]<-tr$bootstrap_variance;TCV[,s]<-tr$bootstrap_CV;GC[,s]<-gr$point_hit_count;GF[,s]<-gr$point_full_group_count;GV[,s]<-gr$bootstrap_hit_variance;GCV[,s]<-gr$bootstrap_hit_CV;CF[,s]<-gr$covariance_factor;cb[[s]]<-z$bootstrap[which(hit)[ci],,drop=FALSE]
 single<-which(ga$Rhodophyta_hit_members==1);ti<-match(gid[single],mem$assembly_group[hit]);check<-abs(gr$bootstrap_hit_variance[single]-tr$bootstrap_variance[ti]);stopifnot(all(is.na(check)|check<1e-8))
 for(label in c('all_Rhodophyta_hits','original_nominal_DE','nuclear_LHC_panel')){
  ix<-switch(label,all_Rhodophyta_hits=rep(TRUE,length(hid)),original_nominal_DE=mem$original_nominal_DE[hit]==1,nuclear_LHC_panel=mem$nuclear_LHC_panel[hit]==1)
  eligible<-ix&tr$point_count>=10&is.finite(tr$bootstrap_CV)
  sample_summaries[[length(sample_summaries)+1]]<-data.frame(sample_id=s,set=label,all_members=sum(ix),point_count_ge10_with_CV=sum(eligible),median_bootstrap_CV=median(tr$bootstrap_CV[eligible]),CV_gt0p5_descriptive=sum(tr$bootstrap_CV[eligible]>.5),CV_gt1_descriptive=sum(tr$bootstrap_CV[eligible]>1))
 }
 ix<-ga$Rhodophyta_hit_members>1&gr$point_hit_count>=10&is.finite(gr$covariance_factor)
 cov_summaries[[length(cov_summaries)+1]]<-data.frame(sample_id=s,multi_hit_groups_count_ge10_with_positive_individual_variance=sum(ix),median_covariance_factor=median(gr$covariance_factor[ix]),factor_lt0p5_descriptive=sum(gr$covariance_factor[ix]<.5),median_group_bootstrap_CV=median(gr$bootstrap_hit_CV[ix],na.rm=TRUE))
 rm(z);gc(FALSE)
}
up<-readRDS(p$upstream_rds)$dds;nf<-normalizationFactors(up)[hid,meta$sample_id,drop=FALSE];ct<-counts(up)[hid,meta$sample_id,drop=FALSE];stopifnot(identical(dimnames(nf),dimnames(TX)),all(ct==round(TX)),all(is.finite(nf)),all(nf>0))
keep<-rowSums(ct>=10)>=4;gkeep<-rowSums(round(GC)>=10)>=4;stopifnot(sum(keep)==16636L)
normalized<-ct/nf;within<-Reduce('+',lapply(c('H','M','L'),function(g)matrixStats::rowVars(normalized[,meta$condition==g,drop=FALSE],useNames=FALSE)))/3
technical<-rowMeans(TV/nf^2);ratio<-ifelse(within>0,technical/within,NA_real_)
txout<-data.frame(transcript_id=hid,assembly_group=mem$assembly_group[hit],original_count_filter_pass=keep,original_nominal_DE=mem$original_nominal_DE[hit],nuclear_LHC_panel=mem$nuclear_LHC_panel[hit],mean_normalized_count=rowMeans(normalized),pooled_within_light_variance=within,mean_technical_variance_fixed_original_factors=technical,technical_to_observed_variance_ratio=ratio)
write_tsv(txout,'transcript_variance_partition_diagnostic.tsv.gz')
gout<-data.frame(ga,count_filter_pass_after_hit_aggregation=gkeep,all12_sum_hit_count=rowSums(GC),all12_sum_full_group_count=rowSums(GF),median_bootstrap_CV=rowMedians(GCV,na.rm=TRUE,useNames=FALSE),median_covariance_factor=rowMedians(CF,na.rm=TRUE,useNames=FALSE),max_library_fraction_count_outside_hits=apply(ifelse(GF>0,(GF-GC)/GF,0),1,max),check.names=FALSE)
write_tsv(gout,'assembly_group_audit.tsv.gz');write_tsv(data.frame(assembly_group=gid,GC,check.names=FALSE),'hit_only_group_estimated_counts.tsv.gz')
write_tsv(do.call(rbind,sample_summaries),'library_uncertainty_summary.tsv');write_tsv(do.call(rbind,cov_summaries),'aggregation_covariance_summary.tsv')
vs<-list()
for(label in c('all_original_fitted','original_nominal_DE','nuclear_LHC_panel')){
 ix<-switch(label,all_original_fitted=keep,original_nominal_DE=mem$original_nominal_DE[hit]==1,nuclear_LHC_panel=mem$nuclear_LHC_panel[hit]==1);v<-ratio[ix&is.finite(ratio)]
 vs[[length(vs)+1]]<-data.frame(set=label,members=sum(ix),finite_ratios=length(v),median_technical_to_observed_variance=median(v),ratio_90=unname(quantile(v,.9)),ratio_gt0p1_descriptive=sum(v>.1),ratio_gt0p5_descriptive=sum(v>.5),ratio_gt1_descriptive=sum(v>1))
}
write_tsv(do.call(rbind,vs),'variance_ratio_summary.tsv')
# Allocation-only perturbations use fixed original factors; no biological resampling or DE refits.
# Independently draw one bootstrap column per library. Preserve within-library transcript covariance.
normalizedPoint<-TX[ci,,drop=FALSE]/nf[ci,,drop=FALSE];directions<-list();scores<-list();pairs<-list(H_vs_M=c('H','M'),L_vs_M=c('L','M'),H_vs_L=c('H','L'))
for(label in names(pairs)){pair<-pairs[[label]];scores[[label]]<-matrix(0,length(ci),1000);directions[[label]]<-log2((rowMeans(normalizedPoint[,meta$condition==pair[1],drop=FALSE])+.5)/(rowMeans(normalizedPoint[,meta$condition==pair[2],drop=FALSE])+.5))}
set.seed(8122026)
for(b in 1:1000){
 draw<-vapply(meta$sample_id,function(s)cb[[s]][,sample.int(30,1)]/nf[ci,s],rep(0,length(ci)))
 for(label in names(pairs)){pair<-pairs[[label]];scores[[label]][,b]<-log2((rowMeans(draw[,meta$condition==pair[1],drop=FALSE])+.5)/(rowMeans(draw[,meta$condition==pair[2],drop=FALSE])+.5))}
}
rr<-list()
for(label in names(pairs)){
 v<-scores[[label]];lo<-matrixStats::rowQuantiles(v,probs=.025,drop=TRUE,useNames=FALSE);hi<-matrixStats::rowQuantiles(v,probs=.975,drop=TRUE,useNames=FALSE);sg<-sign(directions[[label]])
 rr[[label]]<-data.frame(transcript_id=candidate,assembly_group=mem$assembly_group[hit][ci],comparison=label,original_nominal_DE_any=mem$original_nominal_DE[hit][ci],nuclear_LHC_panel=mem$nuclear_LHC_panel[hit][ci],point_log2_normalized_mean_ratio_pc0p5=directions[[label]],technical_draw_q025=lo,technical_draw_q975=hi,fraction_matching_point_direction=rowMeans(sign(v)==sg),Monte_Carlo_combinations=1000,native_bootstraps_per_library=30,not_biological_CI=TRUE)
}
write_tsv(do.call(rbind,rr),'candidate_allocation_stability.tsv.gz')
nominalGroups<-unique(mem$assembly_group[mem$original_nominal_DE==1]);lhcGroups<-unique(mem$assembly_group[mem$nuclear_LHC_panel==1]);ii<-match(nominalGroups,gid)
summary<-list(status='passed',job_id=Sys.getenv('SLURM_JOB_ID'),libraries=12L,bootstrap_replicates_per_library=30L,Rhodophyta_hit_transcripts=35681L,assembly_groups=29542L,total_native_group_members=38267L,groups_with_multiple_hit_transcripts=sum(ga$Rhodophyta_hit_members>1),singleton_native_groups=sum(ga$all_native_members==1),partial_native_groups=sum(ga$partial_native_group),groups_with_supported_alternative_members=sum(ga$supported_alternative_members>0),groups_with_disjoint_KO_flags=sum(ga$function_review=='disjoint_KO_labels_between_members_requires_review'),original_fitted_transcripts=sum(keep),hit_groups_passing_same_count_filter=sum(gkeep),nominal_DE_transcripts=sum(mem$original_nominal_DE),nominal_DE_native_groups=length(nominalGroups),nominal_DE_groups_native_singleton=sum(ga$all_native_members[ii]==1),nominal_DE_transcripts_in_native_singletons=sum(mem$original_nominal_DE[hit][mem$assembly_group[hit]%in%gid[ga$all_native_members==1]]),nuclear_LHC_transcripts=sum(mem$nuclear_LHC_panel),nuclear_LHC_groups=length(lhcGroups),variance_ratio_summary=do.call(rbind,vs),sample_summary=do.call(rbind,sample_summaries),aggregation_covariance_summary=do.call(rbind,cov_summaries),new_DE_hypothesis_tests_run=FALSE,manuscript_and_current_results_changed=FALSE,limitations=c('Bootstrap measures conditional quantification uncertainty, not biological replication or taxonomic truth','Variance ratios are descriptive plug-in diagnostics; they can exceed1 with finite samples','Group counts sum selected hits only; full groups are diagnostic and do not expand membership','Native assembly groups are not validated genes','Allocation stability intervals are not biological confidence intervals or significance tests','Gene effective-length import and normalization have not been executed; tximport and fishpond unavailable in existing R environment'))
write_json(summary,file.path(out,'completion.json'),auto_unbox=TRUE,pretty=TRUE,digits=17);writeLines(capture.output(sessionInfo()),file.path(out,'R_sessionInfo.txt'))
