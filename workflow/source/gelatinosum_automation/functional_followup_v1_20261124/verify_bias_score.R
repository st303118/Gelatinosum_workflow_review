# Independent score-test check for every primary enriched inclusive GO term.
args<-commandArgs(TRUE);root<-args[1];source<-args[2];nchecks<-0L;maxerr<-0
for(c in c("H_vs_M","L_vs_M","H_vs_L")) {
 a<-read.delim(gzfile(file.path(root,"enrichment/inclusive",paste0(c,".primary.tsv.gz"))),check.names=FALSE)
 z<-a[as.logical(a$enriched_FDR05) & is.finite(a$bias_adjusted_score_pvalue),]
 if(!nrow(z))next
 u<-read.delim(gzfile(file.path(root,"enrichment/inclusive",paste0(c,".primary.universe.tsv.gz"))),check.names=FALSE)
 f<-read.delim(gzfile(file.path(source,"tables/full_results/inclusive",paste0(c,".tsv.gz"))),check.names=FALSE)
 for(i in seq_len(nrow(z))) {
  r<-z[i,];q<-u[u$direction==r$direction & u$collection==r$collection,];v<-f[match(q$transcript_id,f$transcript_id),];stopifnot(!anyNA(v$transcript_id));y<-as.numeric(as.logical(q$foreground))
  zl<-as.numeric(scale(log1p(v$length_nt)));ze<-as.numeric(scale(log1p(v$baseMean)));X<-cbind(1,zl,ze,zl^2,ze^2);fit<-glm.fit(X,y,family=binomial(),control=glm.control(epsilon=1e-10,maxit=100));stopifnot(fit$converged)
  mu<-fit$fitted.values;w<-mu*(1-mu);term<-as.numeric(q$transcript_id %in% strsplit(r$background_transcript_IDs,";",fixed=TRUE)[[1]])
  cross<-crossprod(X,w*term);var<-sum(w*term)-as.numeric(t(cross)%*%solve(crossprod(X,w*X),cross));U<-sum(term*(y-mu));p<-pnorm(U/sqrt(var),lower.tail=FALSE);err<-abs(p-r$bias_adjusted_score_pvalue);stopifnot(err<1e-7);maxerr<-max(maxerr,err);nchecks<-nchecks+1L
 }
}
cat(sprintf('Independent R score verification: %d primary enriched entries; maximum absolute p difference %.4g\n',nchecks,maxerr))
