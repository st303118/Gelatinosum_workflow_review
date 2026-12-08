#!/usr/bin/env Rscript
# Source-bound ranked transcript analysis. No count/model/annotation replacement.
options(stringsAsFactors=FALSE, warn=1, digits=17)
args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 1L) stop("Usage: run_ranked.R execution_config.v1.json")
suppressPackageStartupMessages(library(jsonlite))
config_path <- normalizePath(args[[1]], mustWork=TRUE)
cfg <- jsonlite::fromJSON(config_path, simplifyVector=FALSE)
stopifnot(identical(cfg$schema, "ranked_light_response_execution_v1"))
stopifnot(dir.exists(cfg$R_lib))
.libPaths(c(cfg$R_lib, .libPaths()))
suppressPackageStartupMessages(library(fgsea))
suppressPackageStartupMessages(library(limma))
suppressPackageStartupMessages(library(BiocParallel))
stopifnot(as.character(packageVersion("fgsea")) == cfg$fgsea_version,
          as.character(packageVersion("limma")) == cfg$limma_version,
          as.character(packageVersion("cowplot")) == cfg$cowplot_version,
          cfg$fgsea_version == "1.36.2", cfg$limma_version == "3.68.5",
          cfg$cowplot_version == "1.2.0")
RNGkind(kind="L'Ecuyer-CMRG", normal.kind="Inversion", sample.kind="Rejection")
outdir <- file.path(cfg$run, "results")
dir.create(outdir, recursive=TRUE, showWarnings=FALSE)
if (file.exists(file.path(outdir, "R_summary.json"))) stop("Refusing to overwrite a completed R summary")
function_bodies <- character()
for (spec in list(c("fgsea","preparePathwaysAndStats"),c("fgsea","calcGseaStat"),
                  c("fgsea","fgseaMultilevel"),c("limma","camera.default"),
                  c("limma","squeezeVar"),c("limma","rankSumTestWithCorrelation"))) {
    function_bodies <- c(function_bodies,paste0("### ",spec[[1]],"::",spec[[2]]),
                         deparse(getFromNamespace(spec[[2]],spec[[1]]),width.cutoff=120L),"")
}
writeLines(function_bodies,file.path(outdir,"R_installed_function_bodies.txt"))
expected_samples <- c("L2","L3","L7","L8","M2","M6","M7","M8","H1","H2","H7","H8")
resources <- c("inclusive", "conservative")
contrasts <- c("H_vs_M", "L_vs_M", "H_vs_L")
modes <- c("all_transcripts", "fixed_native_group_representative")
collections <- c("GO_BP", "GO_MF", "GO_CC", "KEGG")
workers <- as.integer(cfg$resources$cpus)
stopifnot(workers == 4L, length(cfg$families) == 12L,
          cfg$fgsea$sampleSize == 501, cfg$fgsea$nPermSimple == 10000,
          cfg$fgsea$eps == 1e-10, cfg$fgsea$gseaParam == 1,
          cfg$fgsea$scoreType == "std", cfg$cutoff == 0.05)
if (nzchar(Sys.getenv("SLURM_CPUS_PER_TASK")))
    stopifnot(as.integer(Sys.getenv("SLURM_CPUS_PER_TASK")) >= workers)
family_ids <- vapply(cfg$families, `[[`, character(1), "family")
expected_grid <- as.vector(outer(as.vector(outer(resources, contrasts, paste, sep=".")), modes, paste, sep="."))
stopifnot(!anyDuplicated(family_ids), setequal(family_ids, expected_grid))

utc <- function() format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz="UTC")
progress <- function(event, family="", detail="") {
    cat(utc(), event, family, detail, "\n", sep="\t")
    flush.console()
}
adopted_output_paths <- character()
atomic <- function(path, writer) {
    if (normalizePath(path,mustWork=FALSE) %in% adopted_output_paths) stop("Refusing adopted-byte overwrite: ",path)
    tmp <- tempfile(pattern=paste0(basename(path), ".partial."), tmpdir=dirname(path))
    writer(tmp)
    if (!file.rename(tmp, path)) stop("Could not commit output: ", path)
}
put_json <- function(path, value, compressed=FALSE) {
    atomic(path, function(tmp) {
        con <- if (compressed) gzfile(tmp, open="wt") else file(tmp, open="wt")
        on.exit(close(con))
        jsonlite::write_json(value, con, auto_unbox=TRUE, pretty=!compressed,
                             digits=17, na="null", null="null")
    })
}
put_tsv <- function(path, frame) {
    atomic(path, function(tmp) {
        con <- if (grepl("\\.gz$", path)) gzfile(tmp, open="wt") else file(tmp, open="wt")
        on.exit(close(con))
        write.table(frame, con, sep="\t", quote=FALSE, row.names=FALSE, na="")
    })
}
read_tsv <- function(path) {
    con <- if (grepl("\\.gz$", path)) gzfile(path, open="rt") else file(path, open="rt")
    on.exit(close(con))
    read.delim(con, sep="\t", check.names=FALSE, quote="", comment.char="",
               na.strings=c("", "NA", "NaN"))
}
read_sets <- function(path) {
    con <- gzfile(path, open="rb")
    on.exit(close(con))
    jsonlite::fromJSON(con, simplifyVector=FALSE)
}
capture_warnings <- function(expr) {
    observed <- list()
    value <- withCallingHandlers(force(expr), warning=function(w) {
        observed[[length(observed)+1L]] <<- list(message=conditionMessage(w),
            call=paste(deparse(conditionCall(w)), collapse=" "), observed_UTC=utc())
        # Native warnings remain visible in the durable R stderr log.
    })
    list(value=value, warnings=observed)
}
validate_stats <- function(statistic) {
    if (!is.numeric(statistic) || length(statistic) < 3L || any(!is.finite(statistic)))
        stop("Rank statistics must be finite numeric values")
    ids <- names(statistic)
    if (is.null(ids) || length(ids) != length(statistic) || anyNA(ids) ||
        any(!nzchar(ids)) || anyDuplicated(ids)) stop("Rank identifiers must be unique and nonempty")
    invisible(TRUE)
}
validate_samples <- function(ids) {
    if (!identical(ids, expected_samples)) stop("Original all12 VST sample columns/order do not match")
    invisible(TRUE)
}
validate_sets <- function(pathways, ids, min_size=5L, max_size=500L) {
    if (!is.list(pathways) || !length(pathways) || is.null(names(pathways)) ||
        anyNA(names(pathways)) || any(!nzchar(names(pathways))) || anyDuplicated(names(pathways)))
        stop("Pathway keys must be unique and nonempty")
    for (key in names(pathways)) {
        members <- pathways[[key]]
        if (!is.character(members) || anyNA(members) || any(!nzchar(members)) ||
            anyDuplicated(members) || any(!members %in% ids)) stop("Invalid pathway membership: ", key)
        if (length(members) < min_size || length(members) > max_size || length(members) >= length(ids))
            stop("Pathway size outside qualified interval: ", key)
    }
    invisible(TRUE)
}
pooled_bh <- function(p) {
    if (!is.numeric(p) || any(is.finite(p) & (p < 0 | p > 1))) stop("Invalid probability")
    if (any(is.infinite(p))) stop("Infinite method P value")
    adjusted_input <- p
    adjusted_input[is.na(adjusted_input)] <- 1
    p.adjust(adjusted_input, method="BH", n=length(p))
}
within_collection_bh <- function(p, collection) {
    q <- rep(NA_real_, length(p))
    for (cc in unique(collection)) q[collection == cc] <- pooled_bh(p[collection == cc])
    q
}
must_error <- function(f) inherits(tryCatch({f(); NULL}, error=function(e) e), "error")

# Specific adapter for pinned limma3.68.5 CAMERA rank/two-tail output. The
# native continuity-corrected score can exceed1 at the exact central rank.
# Preserve raw scores; prove that formula for each excess, then bound to1.
adapt_camera_probability <- function(raw_P,statistic,pathways,estimated_correlation,df=9L) {
    stopifnot(as.character(packageVersion("limma")) == "3.68.5")
    if (!is.numeric(raw_P) || any(is.infinite(raw_P)) ||
        any(is.finite(raw_P) & (raw_P < 0 | raw_P > 2))) stop("Invalid native CAMERA rank/two-tail score")
    stopifnot(length(raw_P) == length(pathways),length(estimated_correlation) == length(pathways),
              all(is.finite(estimated_correlation)),is.numeric(statistic),all(is.finite(statistic)),df == 9L)
    above <- is.finite(raw_P) & raw_P > 1
    bounded <- raw_P
    proofs <- list()
    for (i in which(above)) {
        index <- which(names(statistic) %in% pathways[[i]])
        n1 <- length(index);n2 <- length(statistic)-n1
        U <- n1*n2+n1*(n1+1)/2-sum(rank(statistic,ties.method="average")[index])
        mu <- n1*n2/2
        tails <- getFromNamespace("rankSumTestWithCorrelation","limma")(index,
            statistics=unname(statistic),correlation=max(0,estimated_correlation[[i]]),df=df)
        formula_score <- 2*min(tails)
        if (!all(is.finite(tails)) || !all(tails > .5 & tails <= 1) ||
            abs(U-mu) >= .5 || abs(raw_P[[i]]-formula_score) > 1e-12)
            stop("Unproven above-one CAMERA score; no bounding allowed")
        bounded[[i]] <- 1
        proofs[[length(proofs)+1L]] <- list(key=names(pathways)[[i]],raw_score=raw_P[[i]],
            bounded_P=1,U=U,mu=mu,native_tails=unname(tails),native_formula_score=formula_score)
    }
    raw_for_BH <- raw_P;raw_for_BH[is.na(raw_for_BH)] <- 1
    bounded_for_BH <- bounded;bounded_for_BH[is.na(bounded_for_BH)] <- 1
    bh_identical <- identical(p.adjust(raw_for_BH,"BH",n=length(raw_P)),
                             p.adjust(bounded_for_BH,"BH",n=length(raw_P)))
    stopifnot(bh_identical,identical(is.na(raw_P),is.na(bounded)))
    list(P=bounded,raw=raw_P,above_one=above,proof=list(raw_above_one_count=sum(above),
        native_formula_proven_for_all_above_one=TRUE,BH_raw_vs_bounded_identical=bh_identical,
        above_one_terms=proofs,method="limma3.68.5_CAMERA_use.ranks_TRUE_estimated_correlation_two_tail_continuity_score"))
}

# Native2366033 proved identical IDs/order/weights in all12 actual families.
# fastmatch attached only a .match.hash cache to the prepared names vector.
# Accept exactly that opaque pointer metadata; reject all other attributes/types.
native_names_cache_metadata <- function(x) {
    if (!is.character(x)) stop("Native rank names must remain character")
    a <- attributes(x)
    if (is.null(a)) return(list(attribute="none",type="none",class="none"))
    if (length(a) != 1L || !identical(names(a),".match.hash"))
        stop("Unexpected native rank-name attributes")
    cache <- a[[1L]]
    if (typeof(cache) != "externalptr" || !identical(class(cache),"match.hash") ||
        !identical(names(attributes(cache)),"class") ||
        !identical(attr(cache,"class",exact=TRUE),"match.hash"))
        stop("Unexpected fastmatch cache type/class/attributes")
    list(attribute=".match.hash",type="externalptr",class="match.hash")
}
assert_native_name_identity <- function(observed,expected) {
    observed_metadata <- native_names_cache_metadata(observed)
    expected_metadata <- native_names_cache_metadata(expected)
    before_observed <- capture.output(dput(attributes(observed)))
    before_expected <- capture.output(dput(attributes(expected)))
    # Remove only the validated cache attribute from independent deep copies.
    # No native vector, pointer, function or ranking is mutated.
    observed_copy <- unserialize(serialize(observed,NULL))
    expected_copy <- unserialize(serialize(expected,NULL))
    if (observed_metadata$attribute == ".match.hash") attr(observed_copy,".match.hash") <- NULL
    if (expected_metadata$attribute == ".match.hash") attr(expected_copy,".match.hash") <- NULL
    if (!identical(observed_copy,expected_copy)) stop("Native rank-name IDs/order/encoding changed")
    stopifnot(identical(before_observed,capture.output(dput(attributes(observed)))),
              identical(before_expected,capture.output(dput(attributes(expected)))))
    list(observed=observed_metadata,expected=expected_metadata,
         name_values_and_order_identical=TRUE,comparison_does_not_mutate_native_vector=TRUE)
}
assert_prepared_boundary <- function(prepared,statistic,pathways) {
    name_proof <- assert_native_name_identity(names(prepared$stats),names(statistic))
    keys <- names(pathways)
    stopifnot(isTRUE(all.equal(unname(prepared$stats),unname(abs(statistic)),tolerance=1e-14)),
              setequal(names(prepared$filtered),keys),
              all(vapply(prepared$filtered,length,integer(1))[keys] == lengths(pathways)))
    for (key in keys) stopifnot(setequal(names(prepared$stats)[prepared$filtered[[key]]],pathways[[key]]))
    list(rank_rows=length(statistic),tested_terms=length(pathways),
        name_values_and_order_identical=TRUE,native_prepared_weights_match_abs_Wald=TRUE,
        term_keys_counts_and_membership_identical=TRUE,
        native_names_cache_attribute=name_proof$observed$attribute,
        native_names_cache_type=name_proof$observed$type,native_names_cache_class=name_proof$observed$class,
        original_names_cache_attribute=name_proof$expected$attribute,
        comparison_does_not_mutate_native_vector=TRUE)
}

# An independent full running-sum implementation, used only for native fixtures.
reference_es <- function(statistic, members) {
    validate_stats(statistic)
    hit <- names(statistic) %in% members
    m <- sum(hit); N <- length(hit)
    if (!m || m == N) stop("Undefined reference set size")
    w <- abs(statistic[hit]); total <- sum(w)
    hit_increment <- if (total == 0) rep(1/m, m) else w/total
    increments <- rep(-1/(N-m), N)
    increments[hit] <- hit_increment
    running <- cumsum(increments)
    max_es <- max(c(0, running)); min_es <- min(c(0, running))
    if (abs(max_es + min_es) < 1e-12) {
        es <- 0; leading <- character()
    } else if (max_es > -min_es) {
        es <- max_es; leading <- names(statistic)[hit & seq_len(N) <= which.max(running)]
    } else {
        es <- min_es; leading <- rev(names(statistic)[hit & seq_len(N) > which.min(running)])
    }
    list(ES=unname(es), leadingEdge=unname(leading), terminal_sum=unname(tail(running,1L)))
}

# Diagnostic-only reconstruction of the unweighted camera.default QR/statistic
# branch. CAMERA itself is still called below and is authoritative for set tests.
camera_feature_diagnostics <- function(y, design, contrast) {
    p <- ncol(design)
    qc <- qr(contrast)
    rotated_design <- t(qr.qty(qc,t(design)))
    if (qc$qr[1,1] < 0) rotated_design[,1] <- -rotated_design[,1]
    rotated_design <- rotated_design[,c(2:p,1),drop=FALSE]
    qd <- qr(rotated_design)
    stopifnot(qd$rank == p)
    effects <- qr.qty(qd,t(y))
    numerator <- effects[p,]
    if (qd$qr[p,p] < 0) numerator <- -numerator
    residual_effects <- effects[-seq_len(p),,drop=FALSE]
    sigma2 <- colMeans(residual_effects^2)
    sv <- limma::squeezeVar(sigma2,df=ncol(y)-p,covariate=NULL)
    moderated <- numerator/sqrt(sv$var.post)
    stopifnot(all(is.finite(numerator)),all(is.finite(sigma2)),
              all(is.finite(sv$var.post)),all(sv$var.post > 0),all(is.finite(moderated)))
    list(features=data.frame(transcript_id=rownames(y),
        unscaled_contrast_numerator=unname(numerator),residual_sigma2=unname(sigma2),
        posterior_variance=unname(sv$var.post),moderated_statistic=unname(moderated),
        moderated_rank_average=unname(rank(moderated,ties.method="average"))),
        hyperparameters=list(var_prior=unname(sv$var.prior),
            df_prior_as_text=format(sv$df.prior,digits=17,trim=TRUE),
            residual_df=ncol(y)-p,trend.var=FALSE,
            reference="Unweighted camera.default QR and squeezeVar branch; diagnostic only"))
}

progress("START_NATIVE_FIXTURES")
fixture_stats <- setNames(seq(99.5, -99.5, length.out=200L), sprintf("fixture_%03d", seq_len(200L)))
fixture_sets <- list(positive=names(fixture_stats)[1:10],
                     negative=names(fixture_stats)[191:200],
                     dispersed_null=names(fixture_stats)[seq(10,190,by=20)])
validate_stats(fixture_stats); validate_sets(fixture_sets, names(fixture_stats))
fixture_es <- lapply(fixture_sets, function(members) {
    native <- fgsea::calcGseaStat(fixture_stats, match(members,names(fixture_stats)),
                                gseaParam=1, scoreType="std", returnLeadingEdge=TRUE)
    reference <- reference_es(fixture_stats,members)
    stopifnot(abs(native$res-reference$ES) < 1e-10,
              identical(unname(names(fixture_stats)[native$leadingEdge]),reference$leadingEdge),
              abs(reference$terminal_sum) < 1e-10)
    reversed <- sort(-fixture_stats, decreasing=TRUE)
    reverse_native <- fgsea::calcGseaStat(reversed, match(members,names(reversed)),
                                        gseaParam=1, scoreType="std")
    stopifnot(abs(unname(native$res)+unname(reverse_native)) < 1e-10)
    list(ES=unname(native$res), reverse_ES=unname(reverse_native),
         leadingEdge=reference$leadingEdge, independent_running_sum_passed=TRUE)
})
set.seed(20261001L)
fixture_fit <- capture_warnings(fgsea::fgseaMultilevel(pathways=fixture_sets, stats=fixture_stats,
    sampleSize=501, minSize=5, maxSize=50, eps=1e-10, scoreType="std", gseaParam=1,
    nPermSimple=10000, BPPARAM=BiocParallel::SerialParam(RNGseed=20261001L)))
fixture_result <- as.data.frame(fixture_fit$value)
stopifnot(setequal(fixture_result$pathway,names(fixture_sets)))
fixture_result <- fixture_result[match(names(fixture_sets),fixture_result$pathway),]
stopifnot(fixture_result$ES[1] > 0, fixture_result$NES[1] > 0, fixture_result$pval[1] < 0.01,
          fixture_result$ES[2] < 0, fixture_result$NES[2] < 0, fixture_result$pval[2] < 0.01,
          is.finite(fixture_result$pval[3]), fixture_result$pval[3] > 0.01)
bh_fixture_input <- c(.01,.04,.03,.2,NA_real_)
bh_fixture_expected <- c(.05,1/15,1/15,.25,1)
stopifnot(max(abs(pooled_bh(bh_fixture_input)-bh_fixture_expected)) < 1e-14)
duplicate_stats <- fixture_stats; names(duplicate_stats)[2] <- names(duplicate_stats)[1]
na_stats <- fixture_stats; na_stats[2] <- NA_real_
inf_stats <- fixture_stats; inf_stats[2] <- Inf
duplicate_members <- fixture_sets; duplicate_members$positive[2] <- duplicate_members$positive[1]
fixture_guards <- c(duplicate_identifiers=must_error(function() validate_stats(duplicate_stats)),
    NA_statistic=must_error(function() validate_stats(na_stats)),
    infinite_statistic=must_error(function() validate_stats(inf_stats)),
    duplicate_members=must_error(function() validate_sets(duplicate_members,names(fixture_stats))),
    incorrect_sample_order=must_error(function() validate_samples(rev(expected_samples))),
    all_genes_selected=must_error(function() fgsea::calcGseaStat(fixture_stats,seq_along(fixture_stats))))
stopifnot(all(fixture_guards))
zero_weight_stats <- setNames(c(3,2,0,0,0,-2,-3),paste0("zero_",1:7))
zero_weight_members <- names(zero_weight_stats)[3:5]
zero_native <- fgsea::calcGseaStat(zero_weight_stats,3:5,gseaParam=1,scoreType="std")
zero_reference <- reference_es(zero_weight_stats,zero_weight_members)
stopifnot(abs(unname(zero_native)-zero_reference$ES) < 1e-10)

# Exercise the actual native fastmatch cache and deliberate comparator failures.
fixture_prepared <- getFromNamespace("preparePathwaysAndStats","fgsea")(
    pathways=fixture_sets,stats=fixture_stats,minSize=5,maxSize=500,gseaParam=1,scoreType="std")
fixture_prepared_proof <- assert_prepared_boundary(fixture_prepared,fixture_stats,fixture_sets)
stopifnot(fixture_prepared_proof$native_names_cache_attribute == ".match.hash",
          fixture_prepared_proof$native_names_cache_type == "externalptr",
          fixture_prepared_proof$native_names_cache_class == "match.hash")
fixture_names <- names(fixture_prepared$stats)
changed_ID <- unserialize(serialize(fixture_names,NULL)); changed_ID[1] <- "changed_fixture_ID"
changed_order <- fixture_names[c(2L,1L,3:length(fixture_names))]
unknown_attribute <- unserialize(serialize(fixture_names,NULL)); attr(unknown_attribute,"unexpected") <- TRUE
wrong_cache_type <- unserialize(serialize(fixture_names,NULL)); attr(wrong_cache_type,".match.hash") <- "not_a_pointer"
wrong_cache_class <- unserialize(serialize(fixture_names,NULL))
wrong_class_pointer <- attr(wrong_cache_class,".match.hash",exact=TRUE)
class(wrong_class_pointer) <- "unexpected_cache_class"
attr(wrong_cache_class,".match.hash") <- wrong_class_pointer
changed_weight <- unserialize(serialize(fixture_prepared,NULL)); changed_weight$stats[1] <- changed_weight$stats[1] + .125
prepared_boundary_comparator_guards <- c(actual_native_cache_accepted=TRUE,
    changed_ID_rejected=must_error(function() assert_native_name_identity(changed_ID,names(fixture_stats))),
    changed_order_rejected=must_error(function() assert_native_name_identity(changed_order,names(fixture_stats))),
    changed_weight_rejected=must_error(function() assert_prepared_boundary(changed_weight,fixture_stats,fixture_sets)),
    unknown_attribute_rejected=must_error(function() assert_native_name_identity(unknown_attribute,names(fixture_stats))),
    wrong_cache_type_rejected=must_error(function() assert_native_name_identity(wrong_cache_type,names(fixture_stats))),
    wrong_cache_class_rejected=must_error(function() assert_native_name_identity(wrong_cache_class,names(fixture_stats))))
stopifnot(all(prepared_boundary_comparator_guards))

# Central-rank source boundary: pinned native tails yield a score above1.
central_members <- names(fixture_stats)[c(1,200,21,180,41,160,61,140,81,120)]
central_sets <- list(central=central_members)
central_tails <- getFromNamespace("rankSumTestWithCorrelation","limma")(
    which(names(fixture_stats) %in% central_members),statistics=unname(fixture_stats),correlation=.075,df=9)
central_raw <- 2*min(central_tails)
stopifnot(central_raw > 1,central_raw < 2)
# Base p.adjust returns a length1 value unchanged; actual families and collections
# all contain at least18 terms. Use two central sets to test the production case.
singleton_BH_shortcut <- p.adjust(central_raw,method="BH",n=1L)
stopifnot(identical(unname(singleton_BH_shortcut),unname(central_raw)))
central_raw_vector <- rep(unname(central_raw),2L)
central_adapter <- adapt_camera_probability(central_raw_vector,fixture_stats,
    list(central_A=central_members,central_B=central_members),rep(.075,2L))
na_adapter <- adapt_camera_probability(NA_real_,fixture_stats,central_sets,.075)
mixed_probability_adapter <- adapt_camera_probability(c(.01,.2,central_raw,NA_real_),fixture_stats,
    setNames(rep(list(central_members),4L),c("small","moderate","central","missing")),rep(.075,4L))
camera_probability_adapter_guards <- c(
    central_native_score_bounded_to_one=identical(unname(central_adapter$P),rep(1,2L)),
    raw_score_preserved=identical(unname(central_adapter$raw),central_raw_vector),
    BH_raw_vs_bounded_identical=central_adapter$proof$BH_raw_vs_bounded_identical &&
        mixed_probability_adapter$proof$BH_raw_vs_bounded_identical,
    negative_rejected=must_error(function() adapt_camera_probability(-.01,fixture_stats,central_sets,.075)),
    infinite_rejected=must_error(function() adapt_camera_probability(Inf,fixture_stats,central_sets,.075)),
    nonnumeric_rejected=must_error(function() adapt_camera_probability("1",fixture_stats,central_sets,.075)),
    above_two_rejected=must_error(function() adapt_camera_probability(2.01,fixture_stats,central_sets,.075)),
    unproved_above_one_rejected=must_error(function() adapt_camera_probability(1.25,fixture_stats,central_sets,.075)),
    NA_preserved=is.na(na_adapter$P) && is.na(na_adapter$raw))
stopifnot(all(camera_probability_adapter_guards))

# Read and validate the unchanged full matrices once. Actual contrasts use all12 columns.
vst_cache <- list(); vst_closure <- list()
for (resource in resources) {
    candidates <- Filter(function(f) f$resource == resource, cfg$families)
    paths <- unique(vapply(candidates, `[[`, character(1), "vst"))
    stopifnot(length(paths) == 1L)
    raw_vst <- read_tsv(paths[[1]])
    stopifnot(names(raw_vst)[1] == "transcript_id", !anyNA(raw_vst$transcript_id),
              !anyDuplicated(raw_vst$transcript_id), all(nzchar(raw_vst$transcript_id)))
    validate_samples(names(raw_vst)[-1])
    y <- as.matrix(raw_vst[,-1,drop=FALSE]); rownames(y) <- raw_vst$transcript_id
    stopifnot(is.numeric(y), all(is.finite(y)), ncol(y) == 12L,
              nrow(y) == if (resource == "inclusive") 35681L else 1363L)
    vst_cache[[resource]] <- y
    vst_closure[[resource]] <- list(rows=nrow(y), sample_columns=colnames(y),
        all_finite=TRUE, original_unscaled_VST=TRUE, full_resource_matrix=TRUE)
}
# Exercise the exact compressed-JSON adapter for EVERY immutable actual family
# before any production fgsea call. Count/key checks do not depend on test results.
compressed_sets_closure <- list(); actual_prepared_boundary_proofs <- list()
for (family in cfg$families) {
    actual_rows <- read_sets(family$sets)
    stopifnot(is.list(actual_rows),length(actual_rows) == family$terms)
    actual_keys <- vapply(actual_rows,`[[`,character(1),"key")
    actual_collections <- vapply(actual_rows,`[[`,character(1),"collection")
    actual_terms <- vapply(actual_rows,`[[`,character(1),"term")
    actual_pathways <- setNames(lapply(actual_rows,function(x) unlist(x$members,use.names=FALSE)),actual_keys)
    stopifnot(!anyNA(actual_keys),all(nzchar(actual_keys)),!anyDuplicated(actual_keys),
              all(actual_keys == paste(actual_collections,actual_terms,sep="|")),
              all(actual_collections %in% collections),
              !any(actual_terms %in% unlist(cfg$GO_roots_excluded,use.names=FALSE)))
    actual_ranks <- read_tsv(family$ranks)
    stopifnot(all(c("transcript_id","stat","pvalue","padj") %in% names(actual_ranks)),
              nrow(actual_ranks) == family$N,is.numeric(actual_ranks$stat),
              is.numeric(actual_ranks$pvalue),all(is.finite(actual_ranks$pvalue)),
              all(actual_ranks$pvalue >= 0 & actual_ranks$pvalue <= 1))
    actual_statistic <- setNames(actual_ranks$stat,actual_ranks$transcript_id)
    validate_stats(actual_statistic)
    stopifnot(all(names(actual_statistic) %in% rownames(vst_cache[[family$resource]])))
    validate_sets(actual_pathways,names(actual_statistic))
    actual_prepared_run <- capture_warnings(getFromNamespace("preparePathwaysAndStats","fgsea")(
        pathways=actual_pathways,stats=actual_statistic,minSize=5,maxSize=500,gseaParam=1,scoreType="std"))
    actual_proof <- assert_prepared_boundary(actual_prepared_run$value,actual_statistic,actual_pathways)
    actual_proof$family <- family$family
    actual_proof$warnings <- actual_prepared_run$warnings
    actual_prepared_boundary_proofs[[length(actual_prepared_boundary_proofs)+1L]] <- actual_proof
    compressed_sets_closure[[length(compressed_sets_closure)+1L]] <- list(
        family=family$family,compressed_input=family$sets,reader_mode="gzfile_rb",
        expected_terms=family$terms,parsed_terms=length(actual_rows),
        unique_qualified_keys=length(unique(actual_keys)),parsed_rank_rows=nrow(actual_ranks),
        finite_Wald_raw_P_and_exact_rank_member_guards_passed=TRUE,
        count_key_and_member_guards_passed=TRUE)
}
stopifnot(length(compressed_sets_closure) == 12L,
          setequal(vapply(compressed_sets_closure,`[[`,character(1),"family"),family_ids),
          length(actual_prepared_boundary_proofs) == 12L,
          setequal(vapply(actual_prepared_boundary_proofs,`[[`,character(1),"family"),family_ids))
sample_metadata <- data.frame(sample_id=expected_samples,
    condition=factor(substr(expected_samples,1,1), levels=c("M","H","L")),
    row.names=expected_samples)
design <- model.matrix(~condition, sample_metadata)
stopifnot(qr(design)$rank == 3L, nrow(design) == 12L,
          identical(colnames(design), c("(Intercept)","conditionH","conditionL")))
contrast_vectors <- list(H_vs_M=c(0,1,0), L_vs_M=c(0,0,1), H_vs_L=c(0,1,-1))
for (cn in names(contrast_vectors)) names(contrast_vectors[[cn]]) <- colnames(design)
set.seed(20261002L)
camera_fixture_y <- matrix(rnorm(200L*12L,mean=5,sd=.2),nrow=200L,
    dimnames=list(names(fixture_stats),expected_samples))
camera_fixture_y[1:10,sample_metadata$condition == "H"] <-
    camera_fixture_y[1:10,sample_metadata$condition == "H"] + 3
camera_fixture_y[191:200,sample_metadata$condition == "H"] <-
    camera_fixture_y[191:200,sample_metadata$condition == "H"] - 3
camera_fixture <- capture_warnings(limma::camera(camera_fixture_y,index=fixture_sets[1:2],
    design=design,contrast=contrast_vectors$H_vs_M,use.ranks=TRUE,inter.gene.cor=NA_real_,
    allow.neg.cor=FALSE,trend.var=FALSE,sort=FALSE))
camera_fixture_reverse <- capture_warnings(limma::camera(camera_fixture_y,index=fixture_sets[1:2],
    design=design,contrast=-contrast_vectors$H_vs_M,use.ranks=TRUE,inter.gene.cor=NA_real_,
    allow.neg.cor=FALSE,trend.var=FALSE,sort=FALSE))
stopifnot(camera_fixture$value["positive","Direction"] == "Up",
          camera_fixture$value["negative","Direction"] == "Down",
          all(camera_fixture$value$PValue < .05),
          camera_fixture_reverse$value["positive","Direction"] == "Down",
          camera_fixture_reverse$value["negative","Direction"] == "Up",
          max(abs(camera_fixture$value$PValue-camera_fixture_reverse$value$PValue)) < 1e-12)
put_json(file.path(outdir,"native_fixtures.json"), list(status="passed", completed_UTC=utc(),
    independent_ES_and_leading_edge=fixture_es,
    enrichment_positive_negative_and_dispersed_null=fixture_result[,c("pathway","ES","NES","pval","log2err")],
    warnings=list(fgsea=fixture_fit$warnings,CAMERA=camera_fixture$warnings,CAMERA_reversed=camera_fixture_reverse$warnings),
    guards=as.list(fixture_guards),
    zero_member_weight_boundary=list(native_ES=unname(zero_native),reference_ES=zero_reference$ES,passed=TRUE),
    BH=list(input=bh_fixture_input,expected=bh_fixture_expected,actual=pooled_bh(bh_fixture_input),
            missing_P_uses_one_only_for_BH=TRUE),
    CAMERA_positive_negative_and_reverse=list(forward=camera_fixture$value,reverse=camera_fixture_reverse$value,
        all12_full_condition_design=TRUE),actual_all12_VST_closure=vst_closure,
    actual_all12_family_compressed_sets_closure=compressed_sets_closure,
    actual_all12_prepared_boundary_proofs=actual_prepared_boundary_proofs,
    prepared_boundary_comparator_guards=as.list(prepared_boundary_comparator_guards),
    camera_probability_adapter_guards=as.list(camera_probability_adapter_guards),
    camera_probability_central_fixture=list(raw_score=central_raw_vector,native_tails=unname(central_tails),
        singleton_BH_shortcut_returns_raw=identical(unname(singleton_BH_shortcut),unname(central_raw)),
        bounded_P=central_adapter$P,proof=central_adapter$proof)))
progress("NATIVE_FIXTURES_PASSED")
put_tsv(file.path(outdir,"CAMERA_sample_design.tsv"),data.frame(sample_id=rownames(design),design,check.names=FALSE))
put_json(file.path(outdir,"R_start.json"),list(start_UTC=utc(),config_path=config_path,
    R_version=R.version.string, package_versions=list(fgsea=as.character(packageVersion("fgsea")),
    limma=as.character(packageVersion("limma")),cowplot=as.character(packageVersion("cowplot")),
    BiocParallel=as.character(packageVersion("BiocParallel"))),libPaths=.libPaths(),
    package_paths=list(fgsea=find.package("fgsea"),limma=find.package("limma"),cowplot=find.package("cowplot")),
    RNGkind=RNGkind(), backend="BiocParallel::MulticoreParam",workers=workers,
    contrasts=lapply(contrast_vectors,as.list), CAMERA=list(use.ranks=TRUE,inter.gene.cor="NA_estimated_per_set",
    allow.neg.cor=FALSE,trend.var=FALSE,residual_df=9L,
    interpretation="VST-based model/rank sensitivity; not a correction of the original DESeq2 Wald ranks")))

# The Python worker verified/copies the exact67 adopted files before R starts.
# Protect every adopted path from writers and check byte fingerprints unchanged.
stopifnot(!is.null(cfg$adoption),cfg$adoption$prior_job_id == "2366134",
          setequal(names(cfg$adoption$methods),family_ids))
adopt_flags <- cfg$adoption$methods
adopt_fg <- vapply(family_ids,function(id) isTRUE(adopt_flags[[id]]$adopt_fgsea),logical(1))
adopt_ca <- vapply(family_ids,function(id) isTRUE(adopt_flags[[id]]$adopt_camera),logical(1))
stopifnot(sum(adopt_fg) == 8L,sum(adopt_ca) == 7L,all(!adopt_ca | adopt_fg),
          identical(unname(adopt_fg),c(rep(TRUE,8L),rep(FALSE,4L))),
          identical(unname(adopt_ca),c(rep(TRUE,7L),rep(FALSE,5L))))
adopt_manifest <- jsonlite::fromJSON(cfg$adoption$file_manifest$path,simplifyVector=FALSE)
adopt_relative <- names(adopt_manifest$files)
stopifnot(length(adopt_relative) == 67L,!anyDuplicated(adopt_relative),
          all(grepl("^results/[^/]+$",adopt_relative)))
adopted_output_paths <- normalizePath(file.path(cfg$run,adopt_relative),mustWork=TRUE)
adopt_sizes_before <- unname(file.info(adopted_output_paths)$size)
stopifnot(identical(adopt_sizes_before,as.numeric(vapply(adopt_manifest$files,function(x) x$bytes,numeric(1)))))
adopt_md5_before <- unname(tools::md5sum(adopted_output_paths))
stopifnot(!anyNA(adopt_md5_before))
adopted_fgsea_families <- adopted_camera_families <- computed_fgsea_families <- computed_camera_families <- character()
family_summaries <- list()
for (family in cfg$families) {
    id <- family$family
    progress("FAMILY_START",id,paste0("N=",family$N," sets=",family$terms))
    started <- proc.time()[["elapsed"]]
    adopt_this <- adopt_flags[[id]]
    if (isTRUE(adopt_this$adopt_camera)) {
        stopifnot(isTRUE(adopt_this$adopt_fgsea))
        old_summary <- jsonlite::fromJSON(file.path(outdir,paste0(id,".family_summary.json")),simplifyVector=FALSE)
        stopifnot(old_summary$family == id,old_summary$rank_rows == family$N,
                  old_summary$tested_terms == family$terms,old_summary$fgsea_rows == family$terms,
                  old_summary$camera_rows == family$terms,old_summary$seed == family$seed)
        family_summaries[[length(family_summaries)+1L]] <- old_summary
        adopted_fgsea_families <- c(adopted_fgsea_families,id)
        adopted_camera_families <- c(adopted_camera_families,id)
        progress("FAMILY_ADOPTED_BYTE_IDENTICAL",id,"fgsea_and_CAMERA_not_called")
        next
    }
    ranks <- read_tsv(family$ranks)
    stopifnot(all(c("transcript_id","stat","pvalue","padj") %in% names(ranks)),
              nrow(ranks) == family$N, is.numeric(ranks$stat), is.numeric(ranks$pvalue),
              all(is.finite(ranks$pvalue)), all(ranks$pvalue >= 0 & ranks$pvalue <= 1))
    statistic <- setNames(ranks$stat,ranks$transcript_id)
    validate_stats(statistic)
    stopifnot(identical(order(-statistic,names(statistic),method="radix"),seq_along(statistic)))
    tie_members <- sum(duplicated(statistic) | duplicated(statistic,fromLast=TRUE))
    stopifnot(tie_members == family$rank_ties)
    stopifnot(length(statistic) == if (family$resource == "inclusive") {
        if (family$mode == "all_transcripts") 16318L else 12434L
    } else { if (family$mode == "all_transcripts") 776L else 716L })
    set_rows <- read_sets(family$sets)
    stopifnot(length(set_rows) == family$terms)
    keys <- vapply(set_rows,`[[`,character(1),"key")
    pathways <- setNames(lapply(set_rows,function(x) unlist(x$members,use.names=FALSE)),keys)
    validate_sets(pathways,names(statistic))
    meta <- data.frame(key=keys, collection=vapply(set_rows,`[[`,character(1),"collection"),
        term=vapply(set_rows,`[[`,character(1),"term"), name=vapply(set_rows,`[[`,character(1),"name"))
    stopifnot(all(meta$collection %in% collections),
              all(meta$key == paste(meta$collection,meta$term,sep="|")),
              !any(meta$term %in% unlist(cfg$GO_roots_excluded,use.names=FALSE)))
    prepared_run <- capture_warnings(getFromNamespace("preparePathwaysAndStats","fgsea")(
        pathways=pathways,stats=statistic,minSize=5,maxSize=500,gseaParam=1,scoreType="std"))
    prepared <- prepared_run$value
    prepared_boundary_proof <- assert_prepared_boundary(prepared,statistic,pathways)
    if (!isTRUE(adopt_this$adopt_fgsea)) {
        put_tsv(file.path(outdir,paste0(id,".rank_universe.tsv.gz")),
                data.frame(rank=seq_len(nrow(ranks)),ranks,check.names=FALSE))
        put_tsv(file.path(outdir,paste0(id,".prepared_stats.tsv.gz")),
            data.frame(rank=seq_along(prepared$stats),transcript_id=names(prepared$stats),
                original_Wald_stat=unname(statistic[names(prepared$stats)]),native_prepared_weight=unname(prepared$stats)))
        put_json(file.path(outdir,paste0(id,".matched_sets.json.gz")),set_rows,compressed=TRUE)
    }

    if (isTRUE(adopt_this$adopt_fgsea)) {
        fgout <- read_tsv(file.path(outdir,paste0(id,".fgsea.tsv.gz")))
        stopifnot(nrow(fgout) == family$terms,!anyDuplicated(fgout$key),setequal(fgout$key,keys))
        fgout <- fgout[match(keys,fgout$key),,drop=FALSE]
        adopted_fgsea_families <- c(adopted_fgsea_families,id)
        fg_run <- list(warnings=list(list(status="adopted_warning_record_not_available_per_family",
            explanation="No claim of absent native fgsea warnings; original whole-run stderr retained",
            prior_R_stderr=cfg$adoption$prior_R_stderr,prior_R_stderr_sha256=cfg$adoption$prior_R_stderr_sha256)))
        progress("FGSEA_ADOPTED_BYTE_IDENTICAL",id,"native_fgsea_not_called")
    } else {
        set.seed(as.integer(family$seed))
        bp <- BiocParallel::MulticoreParam(workers=workers,RNGseed=as.integer(family$seed),
                                          progressbar=FALSE,stop.on.error=TRUE)
        progress("FGSEA_START",id)
        fg_run <- tryCatch(capture_warnings(fgsea::fgseaMultilevel(pathways=pathways,stats=statistic,
            sampleSize=501,minSize=5,maxSize=500,eps=1e-10,scoreType="std",gseaParam=1,
            nPermSimple=10000,BPPARAM=bp)),finally=BiocParallel::bpstop(bp))
        fg <- as.data.frame(fg_run$value)
        stopifnot(nrow(fg) == length(pathways),!anyDuplicated(fg$pathway),setequal(fg$pathway,keys))
        fg <- fg[match(keys,fg$pathway),,drop=FALSE]
        stopifnot(all(is.finite(fg$ES)),all(fg$size == lengths(pathways)))
        for (i in seq_along(keys)) {
            edge <- as.character(fg$leadingEdge[[i]])
            stopifnot(!anyNA(edge),!anyDuplicated(edge),all(edge %in% pathways[[keys[[i]]]]))
        }
        fgout <- data.frame(family=id,resource=family$resource,contrast=family$contrast,mode=family$mode,
            meta,N_rank_universe=length(statistic),size=fg$size,ES=fg$ES,NES=fg$NES,
            pval=fg$pval,padj_native=fg$padj,log2err=fg$log2err,
            leadingEdge=vapply(fg$leadingEdge,function(x) paste(x,collapse=";"),character(1)),
            leadingEdge_n=lengths(fg$leadingEdge),seed=family$seed,check.names=FALSE)
        fgout$q_BH_pooled <- pooled_bh(fgout$pval)
        fgout$pvalue <- fgout$pval
        fgout$q_BH_all_collections <- fgout$q_BH_pooled
        fgout$q_BH_within_collection <- within_collection_bh(fgout$pval,fgout$collection)
        fgout$unestimated_P <- !is.finite(fgout$pval)
        fgout$test_status <- ifelse(fgout$unestimated_P,"unestimated_P_retained_in_BH_family",
            ifelse(!is.finite(fgout$NES),"P_estimated_NES_unavailable","estimated"))
        fgout$direction <- ifelse(fgout$ES > 0,"Up",ifelse(fgout$ES < 0,"Down","Zero"))
        fgout$p_at_eps_floor <- is.finite(fgout$pval) & fgout$pval <= 1e-10
        fgout$Monte_Carlo_log2err_above_0_5 <- is.finite(fgout$log2err) & fgout$log2err > 0.5
        fgout$pooled_q_near_0_05_range_0_04_to_0_06 <- fgout$q_BH_pooled >= .04 & fgout$q_BH_pooled <= .06
        fgout$FDR05 <- is.finite(fgout$pval) & is.finite(fgout$NES) & fgout$q_BH_pooled < .05
        put_tsv(file.path(outdir,paste0(id,".fgsea.tsv.gz")),fgout)
        progress("FGSEA_COMPLETE",id,paste0("rows=",nrow(fgout)," unavailableP=",sum(fgout$unestimated_P)))
        computed_fgsea_families <- c(computed_fgsea_families,id)
    }

    y <- vst_cache[[family$resource]][names(statistic),expected_samples,drop=FALSE]
    stopifnot(identical(rownames(y),names(statistic)),identical(colnames(y),rownames(design)),all(is.finite(y)))
    progress("CAMERA_START",id)
    cam_run <- capture_warnings(limma::camera(y,index=pathways,design=design,
        contrast=contrast_vectors[[family$contrast]],use.ranks=TRUE,inter.gene.cor=NA_real_,
        allow.neg.cor=FALSE,trend.var=FALSE,sort=FALSE))
    cam <- cam_run$value
    stopifnot(nrow(cam) == length(keys),!anyDuplicated(rownames(cam)),setequal(rownames(cam),keys),
              all(c("NGenes","Correlation","Direction","PValue","FDR") %in% names(cam)))
    cam <- cam[keys,,drop=FALSE]
    stopifnot(all(cam$NGenes == lengths(pathways)),all(is.finite(cam$Correlation)))
    put_tsv(file.path(outdir,paste0(id,".camera_raw_native.tsv.gz")),data.frame(key=keys,cam,check.names=FALSE))
    diagnostic_run <- capture_warnings(camera_feature_diagnostics(y,design,contrast_vectors[[family$contrast]]))
    put_tsv(file.path(outdir,paste0(id,".camera_feature_diagnostics.tsv.gz")),diagnostic_run$value$features)
    put_json(file.path(outdir,paste0(id,".camera_variance_hyperparameters.json")),diagnostic_run$value$hyperparameters)
    camera_probability <- adapt_camera_probability(cam$PValue,
        setNames(diagnostic_run$value$features$moderated_statistic,diagnostic_run$value$features$transcript_id),
        pathways,cam$Correlation,df=nrow(design)-qr(design)$rank)
    for (cc in unique(meta$collection)) {
        raw_cc <- cam$PValue[meta$collection == cc];raw_cc[is.na(raw_cc)] <- 1
        bounded_cc <- camera_probability$P[meta$collection == cc];bounded_cc[is.na(bounded_cc)] <- 1
        stopifnot(identical(p.adjust(raw_cc,"BH",n=length(raw_cc)),p.adjust(bounded_cc,"BH",n=length(raw_cc))))
    }
    put_json(file.path(outdir,paste0(id,".camera_probability_adapter_proof.json")),camera_probability$proof)
    camout <- data.frame(family=id,resource=family$resource,contrast=family$contrast,mode=family$mode,
        meta,N_rank_universe=nrow(y),NGenes=cam$NGenes,Correlation=cam$Correlation,
        effective_nonnegative_correlation=pmax(0,cam$Correlation),
        effective_variance_inflation_factor=1+(cam$NGenes-1)*pmax(0,cam$Correlation),
        Direction=cam$Direction,PValue=camera_probability$P,FDR_native=cam$FDR,
        PValue_raw_native=camera_probability$raw,native_PValue_raw=camera_probability$raw,
        PValue_raw_above_one=camera_probability$above_one,native_PValue_above_one=camera_probability$above_one,
        residual_degrees_of_freedom=nrow(design)-qr(design)$rank,
        model="existing_unscaled_blind_VST_full_condition_model_rank_sensitivity",check.names=FALSE)
    camout$q_BH_pooled <- pooled_bh(camout$PValue)
    camout$pvalue <- camout$PValue
    camout$q_BH_all_collections <- camout$q_BH_pooled
    camout$q_BH_within_collection <- within_collection_bh(camout$PValue,camout$collection)
    camout$unestimated_P <- !is.finite(camout$PValue)
    camout$test_status <- ifelse(camout$unestimated_P,"unestimated_P_retained_in_BH_family","estimated")
    camout$FDR05 <- is.finite(camout$PValue) & camout$q_BH_pooled < .05
    put_tsv(file.path(outdir,paste0(id,".camera.tsv.gz")),camout)
    computed_camera_families <- c(computed_camera_families,id)
    put_json(file.path(outdir,paste0(id,".warnings.json")),list(family=id,
        prepare=prepared_run$warnings,fgsea=fg_run$warnings,CAMERA=cam_run$warnings,
        CAMERA_feature_diagnostics=diagnostic_run$warnings))
    progress("CAMERA_COMPLETE",id,paste0("rows=",nrow(camout)))
    annotation_counts <- lapply(collections,function(cc) {
        annotated <- unique(unlist(pathways[meta$collection == cc],use.names=FALSE))
        list(collection=cc,tested_terms=sum(meta$collection == cc),
            ranked_members_in_tested_sets=length(annotated),
            ranked_members_outside_tested_sets=length(statistic)-length(annotated))
    })
    summary <- list(family=id,resource=family$resource,contrast=family$contrast,mode=family$mode,
        rank_rows=nrow(ranks),tested_terms=length(pathways),fgsea_rows=nrow(fgout),camera_rows=nrow(camout),
        seed=family$seed,rank_tie_members=tie_members,zero_rank_statistics=sum(statistic == 0),
        prepared_boundary_proof=prepared_boundary_proof,
        CAMERA_probability_adapter_proof=camera_probability$proof,
        fgsea_execution=if(isTRUE(adopt_this$adopt_fgsea)) "adopted_not_recomputed" else "computed_this_run",
        CAMERA_execution="computed_this_run",
        fgsea_unestimated_P=sum(fgout$unestimated_P),camera_unestimated_P=sum(camout$unestimated_P),
        fgsea_pooled_BH_FDR05=sum(fgout$FDR05),camera_pooled_BH_FDR05=sum(camout$FDR05),
        fgsea_eps_floor_terms=sum(fgout$p_at_eps_floor),full_BH_family_n=length(pathways),
        annotation_membership_scope="All eligible transcripts remain ranked, including unannotated; counts below refer to tested sets only",
        collection_coverage=annotation_counts,backend="MulticoreParam",workers=workers,RNGkind=RNGkind(),
        elapsed_seconds=proc.time()[["elapsed"]]-started,completed_UTC=utc())
    stopifnot(summary$rank_rows == family$N,summary$tested_terms == family$terms,
              summary$fgsea_rows == family$terms,summary$camera_rows == family$terms)
    put_json(file.path(outdir,paste0(id,".family_summary.json")),summary)
    family_summaries[[length(family_summaries)+1L]] <- summary
    progress("FAMILY_COMPLETE",id,paste0("fgseaFDR=",sum(fgout$FDR05)," cameraFDR=",sum(camout$FDR05)))
}
stopifnot(length(family_summaries) == 12L,
          setequal(vapply(family_summaries,`[[`,character(1),"family"),expected_grid),
          all(vapply(family_summaries,function(x) x$tested_terms == x$fgsea_rows && x$tested_terms == x$camera_rows,logical(1))))
stopifnot(identical(adopt_md5_before,unname(tools::md5sum(adopted_output_paths))),
          identical(adopt_sizes_before,unname(file.info(adopted_output_paths)$size)),
          identical(adopted_fgsea_families,unname(family_ids[adopt_fg])),
          identical(adopted_camera_families,unname(family_ids[adopt_ca])),
          identical(computed_fgsea_families,unname(family_ids[!adopt_fg])),
          identical(computed_camera_families,unname(family_ids[!adopt_ca])))
put_json(file.path(outdir,"adoption_method_journal.json"),list(status="passed",prior_job_id="2366134",
    adopted_fgsea_families=adopted_fgsea_families,adopted_camera_families=adopted_camera_families,
    computed_fgsea_families=computed_fgsea_families,computed_camera_families=computed_camera_families,
    adopted_files=length(adopted_output_paths),adopted_byte_fingerprints_and_sizes_unchanged=TRUE,
    worker_SHA256_manifest=cfg$adoption$file_manifest,
    note="R protected all adopted paths and checked before/after MD5+size; worker independently checks exact source SHA256 before and after execution",
    completed_UTC=utc()))
writeLines(capture.output(sessionInfo()),file.path(outdir,"R_sessionInfo.txt"))
put_json(file.path(outdir,"R_summary.json"),list(status="passed",completed_UTC=utc(),
    families=family_summaries,native_fixtures="passed",all12_sample_columns=expected_samples,
    full_candidate_rows_and_original_labels_preserved=TRUE,no_gene_aggregation_or_DESeq2_refit=TRUE,
    fgsea_settings=cfg$fgsea,RNGkind=RNGkind(),backend="MulticoreParam",workers=workers,
    multiple_testing="Full tested term family pooled over GO BP/MF/CC and KEGG perresource/contrast/mode; missing P uses1 only for BH; withincollection BH secondary",
    correlation_sensitivity="CAMERA on matching existing unscaled VST; use.ranks=TRUE inter.gene.cor=NA allow.neg.cor=FALSE trend.var=FALSE; full12 condition design residual_df9",
    robustness_policy="Tested, same direction and pooledBH<.05 in fgsea and CAMERA for BOTH all-transcript and fixed-representative modes; method agreement is sensitivity, not independent replication",
    Monte_Carlo_flags=list(high_error_log2err_above=.5,borderline_pooled_q_interval=c(.04,.06),eps_floor=1e-10)))
progress("ALL_FAMILIES_PASSED")
