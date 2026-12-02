#!/usr/bin/env Rscript
# AUPRC, PR curves, paired link bootstrap intervals and P values for one
# selected cohort, with a sorted-threshold estimator checked against the vendored functions.
#
# Usage:
#   auprc_metrics.R --input metric_input.tsv --outdir DIR --common-dir workflow/scripts/common \
#     [--curves rocr|weighted|none] [--iterations R] [--seed 42] [--weighted] \
#     [--comparisons "model:reference,model:reference"] [--confidence 0.95]
#
# Input columns: name, Regulated (TRUE/FALSE), optional weight in [0, 1],
# then one column per predictor (higher = more likely regulated). Every row
# must have finite scores for every predictor (the selected metric cohort).
#
# Outputs in DIR:
#   point_statistics.tsv  AUPRC on the full cohort for every predictor
#   pr_curves.tsv         ROCR (unweighted) or yardstick (weighted) PR vertices
#   statistics.tsv        bootstrap percentile intervals (process_ci output)
#   bootstrap_draws.tsv.gz  R x predictors bootstrap AUPRC draws
#   pvalues.tsv           paired AUPRC differences and two-sided P values
#   r_versions.tsv
#
# AUPRC: yardstick::pr_curve (optionally with case weights), first row
# removed (calculate_performance_one_pred), last row removed
# (calculate_auprc), caTools::trapz. One boot() call with set.seed(seed)
# resamples links; the same index matrix is shared by all predictors, so
# intervals and differences are paired. P values invert two-sided percentile
# intervals: p = smallest alpha on seq(0, 1, 1/R) whose (1 - alpha) boot.ci
# percentile interval for the difference excludes zero, reported as
# max(p, 1/R) with `below_resolution` when p < 1/R.
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(tibble); library(rlang)
  library(data.table); library(ROCR); library(caTools); library(yardstick)
  library(boot)
})

parse_args <- function(args) {
  out <- list(curves = "none", iterations = 0L, seed = 42L, weighted = FALSE,
              comparisons = "", confidence = 0.95, correction = "none", family = "")
  i <- 1
  while (i <= length(args)) {
    key <- sub("^--", "", args[i])
    if (key == "weighted") { out$weighted <- TRUE; i <- i + 1; next }
    out[[gsub("-", "_", key)]] <- args[i + 1]
    i <- i + 2
  }
  out$iterations <- as.integer(out$iterations)
  out$seed <- as.integer(out$seed)
  out$confidence <- as.numeric(out$confidence)
  out
}

opt <- parse_args(commandArgs(trailingOnly = TRUE))
source(file.path(opt$common_dir, "load_crispr_comparison.R"))
load_crispr_comparison(opt$common_dir)

write_tsv <- function(x, path) write.table(x, path, sep = "\t", row.names = FALSE, quote = FALSE)
dir.create(opt$outdir, recursive = TRUE, showWarnings = FALSE)

input <- read.delim(opt$input, check.names = FALSE, stringsAsFactors = FALSE)
if (!all(c("name", "Regulated") %in% names(input))) stop("Missing name / Regulated")
if (anyDuplicated(input$name)) stop("Duplicate link names")
input$Regulated <- factor(toupper(as.character(input$Regulated)), levels = c("FALSE", "TRUE"))
predictors <- setdiff(names(input), c("name", "Regulated", "weight", "dataset"))
if (anyNA(input) || !all(vapply(input[predictors], function(x) all(is.finite(x)), logical(1)))) {
  stop("Input must contain finite metric scores")
}
if (length(unique(input$Regulated)) != 2) stop("Both labels are required")
if (opt$weighted && (!"weight" %in% names(input) || any(input$weight < 0 | input$weight > 1))) {
  stop("Weighted metrics require case weights between 0 and 1")
}
if (!opt$weighted) input$weight <- NULL

positive <- input$Regulated == "TRUE"
baseline <- if (opt$weighted) sum(input$weight[positive]) / sum(input$weight) else mean(positive)
counts <- data.frame(n_pairs = nrow(input), n_positive = sum(positive), n_negative = sum(!positive),
                     weighted = opt$weighted, baseline_precision = baseline)

point <- data.frame(model_id = predictors, auprc = vapply(predictors, function(pred) {
  calculate_performance_one_pred(input, pred, NA_real_, "auprc", opt$weighted)
}, numeric(1)), row.names = NULL)
point <- cbind(point, counts)
if (opt$weighted) {
  point$positive_weight <- sum(input$weight[positive])
  point$negative_weight <- sum(input$weight[!positive])
}

if (opt$curves == "rocr") {
  if (opt$weighted) stop("ROCR curves are unweighted")
  merged <- input %>% pivot_longer(all_of(predictors), names_to = "pred_uid", values_to = "pred_value")
  merged$Regulated <- as.logical(as.character(merged$Regulated))
  pred_config <- data.frame(pred_uid = predictors, inverse_predictor = FALSE)
  curves <- calcPRCurves(merged, pred_config, pos_col = "Regulated")
  write_tsv(curves, file.path(opt$outdir, "pr_curves.tsv"))
  # Agreement between the ROCR curve and the bootstrap estimator.
  point$rocr_trapezoid <- vapply(predictors, function(pred) {
    pr <- curves[curves$pred_uid == pred, ] %>% arrange(recall, desc(precision))
    calculate_auprc(pr)
  }, numeric(1))
} else if (opt$curves == "weighted") {
  curves <- bind_rows(lapply(predictors, function(pred) {
    pr <- if (opt$weighted) {
      pr_curve(input, !!sym(pred), truth = Regulated, event_level = "second", case_weights = weight)
    } else {
      pr_curve(input, !!sym(pred), truth = Regulated, event_level = "second")
    }
    pr$model_id <- pred
    pr$included_in_auprc <- seq_len(nrow(pr)) > 1 & seq_len(nrow(pr)) < nrow(pr)
    pr
  }))
  write_tsv(curves, file.path(opt$outdir, "pr_curves.tsv"))
}
write_tsv(point, file.path(opt$outdir, "point_statistics.tsv"))

if (opt$iterations > 0) {
  # Fixed score order and tied thresholds avoid re-sorting every resample.
  weight <- if (opt$weighted) input$weight else rep(1, nrow(input))
  orders <- lapply(input[predictors], order, decreasing=TRUE)
  ends <- Map(function(x, idx) which(!duplicated(x[idx], fromLast=TRUE)), input[predictors], orders)
  estimate <- function(dat, indices) {
    multiplicity <- tabulate(indices, nbins=nrow(dat))
    mass <- multiplicity * weight
    positives <- mass * positive
    total_positive <- sum(positives)
    if (total_positive == 0 || total_positive == sum(mass)) return(rep(NA_real_, length(predictors)))
    vapply(predictors, function(m) {
      idx <- orders[[m]]
      last <- ends[[m]]
      present <- cumsum(multiplicity[idx])[last]
      last <- last[!duplicated(c(0, present))[-1]]
      last <- head(last, -1L)
      tp <- cumsum(positives[idx])[last]
      precision <- tp / cumsum(mass[idx])[last]
      keep <- is.finite(precision)
      recall <- tp[keep] / total_positive
      precision <- precision[keep]
      sum(diff(recall) * (head(precision, -1L) + tail(precision, -1L)) / 2)
    }, numeric(1))
  }
  set.seed(opt$seed)
  for (indices in c(list(seq_len(nrow(input))),
                   replicate(8, sample.int(nrow(input), replace=TRUE), simplify=FALSE))) {
    reference <- calculate_performance(input, indices, metric="auprc", thresholds=NULL, weighted=opt$weighted)
    stopifnot(isTRUE(all.equal(estimate(input, indices), reference, tolerance=1e-12, check.attributes=FALSE)))
  }
  set.seed(opt$seed)
  message("Running ", opt$iterations, " paired link bootstraps on ", length(predictors), " predictors")
  bs <- boot(input, statistic=estimate, R=opt$iterations, parallel="no", ncpus=1)
  colnames(bs$t) <- names(bs$t0)

  if (!all(is.finite(bs$t))) stop("Non-finite bootstrap AUPRC")
  stopifnot(max(abs(bs$t0[predictors] - point$auprc)) < 1e-12)
  ci <- lapply(seq_along(bs$t0), FUN = boot.ci, boot.out = bs, conf = opt$confidence, type = "perc")
  stats <- process_ci(ci, boot = bs, metric = "auprc")
  names(stats)[names(stats) == "id"] <- "model_id"
  names(stats)[names(stats) == "full"] <- "auprc"
  names(stats)[names(stats) == "lower"] <- "ci_lower"
  names(stats)[names(stats) == "upper"] <- "ci_upper"
  stats <- cbind(stats, counts)
  stats$iterations <- opt$iterations
  stats$seed <- opt$seed
  write_tsv(stats, file.path(opt$outdir, "statistics.tsv"))
  draws <- as.data.frame(bs$t)
  draws$replicate <- seq_len(nrow(draws))
  handle <- gzfile(file.path(opt$outdir, "bootstrap_draws.tsv.gz"), "w")
  write.table(draws, handle, sep = "\t", row.names = FALSE, quote = FALSE)
  close(handle)

  pairs <- if (nzchar(opt$comparisons)) strsplit(strsplit(opt$comparisons, ",")[[1]], ":") else list()
  results <- lapply(pairs, function(pair) {
    model <- pair[1]; reference <- pair[2]
    delta <- bs
    delta$t0 <- unname(bs$t0[model] - bs$t0[reference])
    delta$t <- matrix(bs$t[, model] - bs$t[, reference], ncol = 1)
    interval <- boot.ci(delta, conf = opt$confidence, type = "perc")$percent[1, 4:5]
    alpha <- seq(0, 1, by = 1 / opt$iterations)
    bounds <- suppressWarnings(boot.ci(delta, conf = 1 - alpha, type = "perc"))$percent[, 4:5]
    excludes <- !(bounds[, 1] <= 0 & bounds[, 2] >= 0)
    raw <- if (any(excludes)) alpha[which(excludes)[1]] else 1
    data.frame(model_id = model, reference_id = reference,
               auprc = unname(bs$t0[model]), reference_auprc = unname(bs$t0[reference]),
               delta_auprc = delta$t0, ci_lower = interval[1], ci_upper = interval[2],
               p_raw = max(raw, 1 / opt$iterations), below_resolution = raw < 1 / opt$iterations,
               n_bootstrap = opt$iterations, n_pairs = nrow(input), n_positive = sum(positive),
               weighted = opt$weighted, correction = "none",
               method = "Two-sided percentile-bootstrap interval inversion; paired links",
               row.names = NULL)
  })
  if (length(results)) {
    tests <- do.call(rbind, results)
    if (!opt$correction %in% c("none", "BH")) stop("Unsupported P-value correction")
    if (opt$correction == "BH") {
      tests$family <- opt$family
      tests$n_tests <- nrow(tests)
      tests$correction <- "Benjamini-Hochberg"
      tests$p_adj_bh <- p.adjust(tests$p_raw, method="BH")
    }
    write_tsv(tests, file.path(opt$outdir, "pvalues.tsv"))
  }
}

packages <- c("ROCR", "caTools", "yardstick", "boot", "dplyr", "tidyr", "data.table")
versions <- data.frame(package = c("R", packages), version = c(as.character(getRversion()),
  vapply(packages, function(p) as.character(packageVersion(p)), character(1))))
write_tsv(versions, file.path(opt$outdir, "r_versions.tsv"))
