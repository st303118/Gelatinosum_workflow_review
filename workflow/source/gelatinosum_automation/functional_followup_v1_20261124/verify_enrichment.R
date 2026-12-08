# Independent native R reconstruction of Fisher tails and BH, not the Python implementation.
args<-commandArgs(TRUE); root<-args[1]; paths<-list.files(file.path(root,"enrichment"),pattern="[.](primary|representative|no_independent_filtering)[.]tsv[.]gz$",recursive=TRUE,full.names=TRUE)
stopifnot(length(paths)==18)
rows<-0L;families<-0L
for (p in paths) {
 a<-read.delim(gzfile(p),check.names=FALSE,stringsAsFactors=FALSE)
 if(!nrow(a))next
 e<-phyper(a$k_term_FDR_foreground-1,a$K_term_background,a$N_annotated_background-a$K_term_background,a$n_annotated_FDR_foreground,lower.tail=FALSE)
 stopifnot(max(abs(e-a$pvalue))<1e-11)
 for(d in unique(a$direction)) {
  ix<-which(a$direction==d);q<-p.adjust(e[ix],method="BH");stopifnot(max(abs(q-a$q_BH_all_collections[ix]))<1e-10);families<-families+1L
  for(c in unique(a$collection[ix])) {
   j<-ix[a$collection[ix]==c];stopifnot(max(abs(p.adjust(e[j],method="BH")-a$q_BH_within_collection[j]))<1e-10)
  }
 }
 rows<-rows+nrow(a)
}
cat(sprintf('Independent R Fisher/BH verification passed: %d rows, %d pooled families, %d files\n',rows,families,length(paths)))
