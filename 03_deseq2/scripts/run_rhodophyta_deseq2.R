# Rscript run_rhodophyta_deseq2_v3.R counts.tsv.gz lengths.tsv.gz tpm.tsv.gz samples.tsv output_directory
args <- commandArgs(trailingOnly = TRUE)
if(length(args) != 5L) stop('Supply counts, effective lengths, TPM, sample metadata and a new output directory.')
suppressPackageStartupMessages(library(DESeq2))
suppressPackageStartupMessages(library(BiocParallel))
options(stringsAsFactors = FALSE, digits = 17)
stopifnot(as.character(packageVersion('DESeq2')) == '1.50.2')
out <- args[5]
if(file.exists(out)) stop('The output directory already exists. Choose a new directory.')
read_matrix <- function(path) {
  x <- read.delim(path, check.names = FALSE)
  stopifnot(ncol(x) == 13L, !anyDuplicated(x[[1]]), !anyDuplicated(names(x)[-1]))
  m <- as.matrix(x[, -1, drop = FALSE]); storage.mode(m) <- 'double'; rownames(m) <- x[[1]]
  stopifnot(all(is.finite(m)))
  m
}
estimated <- read_matrix(args[1]); lengths <- read_matrix(args[2]); tpm <- read_matrix(args[3])
meta <- read.delim(args[4], check.names = FALSE)
stopifnot(all(c('sample_id', 'condition') %in% names(meta)), nrow(meta) == 12L,
          !anyDuplicated(meta$sample_id), all(table(meta$condition) == 4L),
          setequal(meta$condition, c('H','M','L')),
          nrow(estimated) == 35681L, identical(dimnames(estimated), dimnames(lengths)),
          identical(dimnames(estimated), dimnames(tpm)),
          setequal(colnames(estimated), meta$sample_id), all(estimated >= 0), all(lengths > 0), all(tpm >= 0))
estimated <- estimated[, meta$sample_id, drop = FALSE]
lengths <- lengths[, meta$sample_id, drop = FALSE]
tpm <- tpm[, meta$sample_id, drop = FALSE]
meta$condition <- factor(meta$condition, levels = c('M','L','H'))
rownames(meta) <- meta$sample_id
stopifnot(qr(model.matrix(~ condition, meta))$rank == 3L)

# The native importer rounds Salmon estimates and retains effective lengths.
dds <- DESeqDataSetFromTximport(
  list(counts = estimated, abundance = tpm, length = lengths, countsFromAbundance = 'no'),
  colData = meta, design = ~ condition)
stopifnot(all(counts(dds) == round(estimated)))
# Estimate the expression reference on the full Rhodophyta-hit set before filtering.
dds <- estimateSizeFactors(dds, type = 'ratio')
nf <- normalizationFactors(dds)
keep <- rowSums(counts(dds) >= 10) >= 4L
stopifnot(all(is.finite(nf)), all(nf > 0), sum(keep) == 16636L)
normalized <- counts(dds, normalized = TRUE)
workers <- as.integer(Sys.getenv('RNASEQ_WORKERS', '4'))
stopifnot(is.finite(workers), workers >= 1L)
bp <- if(workers == 1L) SerialParam() else MulticoreParam(workers = workers, progressbar = FALSE)
# Match the executed model construction: a clean eligible-only count object with fixed factors.
fitted <- DESeqDataSetFromMatrix(counts(dds)[keep, , drop = FALSE], meta, ~ condition)
normalizationFactors(fitted) <- nf[keep, , drop = FALSE]
fitted <- DESeq(fitted, test = 'Wald', fitType = 'parametric', betaPrior = FALSE,
                minReplicatesForReplace = Inf, parallel = workers > 1L, BPPARAM = bp)
stopifnot(all(mcols(fitted)$betaConv),
          identical(counts(fitted), counts(dds)[keep, , drop = FALSE]),
          identical(normalizationFactors(fitted), nf[keep, , drop = FALSE]))
dir.create(out, recursive = TRUE)
write_gz <- function(x, filename) {
  con <- gzfile(file.path(out, filename), 'wt'); on.exit(close(con))
  write.table(x, con, sep = '\t', quote = FALSE, row.names = FALSE, na = '')
}
write_gz(data.frame(transcript_id = rownames(dds), nf, check.names = FALSE), 'normalization_factors.tsv.gz')
write_gz(data.frame(transcript_id = rownames(dds), normalized, check.names = FALSE), 'normalized_counts.tsv.gz')
write_gz(data.frame(transcript_id = rownames(dds), rounded_count_filter_pass = keep,
                    samples_with_count_ge10 = rowSums(counts(dds) >= 10)), 'count_filter.tsv.gz')
summaries <- list(); significant_ids <- character()
for(pair in list(c('H','M'), c('L','M'), c('H','L'))) {
  a <- pair[1]; b <- pair[2]; label <- paste(a, 'vs', b, sep = '_')
  result <- results(fitted, contrast = c('condition', a, b), alpha = .05,
                    pAdjustMethod = 'BH', independentFiltering = TRUE, cooksCutoff = TRUE)
  table <- data.frame(transcript_id = rownames(dds), contrast = label, count_filter_pass = keep,
                      count_filter_samples_ge10 = rowSums(counts(dds) >= 10),
                      all12_mean_normalized_count = rowMeans(normalized))
  table$dispersion <- NA_real_; table$dispersion[keep] <- dispersions(fitted)
  table$max_Cooks <- NA_real_; table$max_Cooks[keep] <- mcols(fitted)$maxCooks
  table$beta_converged <- NA; table$beta_converged[keep] <- mcols(fitted)$betaConv
  for(k in names(as.data.frame(result))) {
    table[[k]] <- NA_real_
    table[keep, k] <- as.data.frame(result)[[k]]
  }
  table$mean_normalized_A <- rowMeans(normalized[, meta$condition == a, drop = FALSE])
  table$mean_normalized_B <- rowMeans(normalized[, meta$condition == b, drop = FALSE])
  table$significant_FDR05 <- !is.na(table$padj) & table$padj < .05
  table$Wald95_log2FC_low <- table$log2FoldChange - qnorm(.975)*table$lfcSE
  table$Wald95_log2FC_high <- table$log2FoldChange + qnorm(.975)*table$lfcSE
  table$test_status <- ifelse(!keep, 'low_count_prefilter',
    ifelse(is.na(table$pvalue), 'pvalue_unavailable_outlier_or_fit',
      ifelse(is.na(table$padj), 'independent_filtered', 'tested_with_padj')))
  table$test_status[rowSums(counts(dds)) == 0] <- 'all_zero_counts'
  table$direction <- ifelse(is.na(table$log2FoldChange), 'not_tested',
    ifelse(table$log2FoldChange > 0, 'up', ifelse(table$log2FoldChange < 0, 'down', 'zero')))
  write_gz(table, paste0(label, '.tsv.gz'))
  significant_ids <- union(significant_ids, table$transcript_id[table$significant_FDR05])
  summaries[[label]] <- data.frame(contrast = label, eligible_transcripts = sum(keep),
    significant = sum(table$significant_FDR05),
    higher_in_first_condition = sum(table$significant_FDR05 & table$direction == 'up'),
    lower_in_first_condition = sum(table$significant_FDR05 & table$direction == 'down'))
}
write.table(do.call(rbind, summaries), file.path(out, 'summary.tsv'), sep = '\t', row.names = FALSE, quote = FALSE)
writeLines(significant_ids, file.path(out, 'significant_transcripts_any_comparison.txt'))
write.table(meta, file.path(out, 'samples.tsv'), sep = '\t', row.names = FALSE, quote = FALSE)
saveRDS(fitted, file.path(out, 'DESeq2_fitted_model.rds'), compress = TRUE)
writeLines(capture.output(sessionInfo()), file.path(out, 'sessionInfo.txt'))
