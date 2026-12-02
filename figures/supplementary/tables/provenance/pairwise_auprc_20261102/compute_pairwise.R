#!/usr/bin/env Rscript
# All predictor pairs on the frozen Figure 1 Cerberus cohorts.
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(tibble); library(rlang)
  library(data.table); library(yardstick); library(caTools); library(boot)
})
options(digits=17)
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE))
out <- dirname(normalizePath(script))
tables <- dirname(dirname(out))
figures <- dirname(dirname(tables))
figure <- file.path(figures, "figure_1_cerb")
inputs <- file.path(figure, "analysis/task14_cerberus")
for (file in c("crisprComparisonPlotFunctions.R", "crisprComparisonBootstrapFunctions.R")) {
  for (expression in parse(file.path(figures, "_shared/vendor", file))) {
    if (is.call(expression) && identical(expression[[1]], as.name("<-")) &&
        is.call(expression[[3]]) && identical(expression[[3]][[1]], as.name("function"))) {
      eval(expression, envir=.GlobalEnv)
    }
  }
}
pilot <- "--pilot" %in% commandArgs(trailingOnly=TRUE)
iterations <- if (pilot) 20L else 10000L
groups <- c("all", "0_20kb", "20_100kb", "100kb_1mb", "heldout")
counts <- c(7638L, 381L, 1300L, 5957L, 1798L)
positives <- c(425L, 180L, 181L, 64L, 63L)
models <- c("ag_rna_gradient_dual", "ag_permutation_midpoint",
  "cerberus_rna_gradient", "cerberus_permutation", "re2g_extended",
  "re2g_dnase", "abc_extended", "abc_dnase", "distance_to_tss")
all_results <- list()
run_records <- list()
started <- proc.time()[["elapsed"]]

for (g in seq_along(groups)) {
  group <- groups[g]
  weighted <- group == "heldout"
  predictors <- if (weighted) setdiff(models, c("re2g_extended", "abc_extended")) else models
  input <- file.path(inputs, if (weighted) "heldout" else file.path("primary", group), "metric_input.tsv")
  data <- read.delim(input, check.names=FALSE)
  data$Regulated <- factor(toupper(as.character(data$Regulated)), levels=c("FALSE", "TRUE"))
  stopifnot(nrow(data)==counts[g], sum(data$Regulated=="TRUE")==positives[g],
    !anyDuplicated(data$name), !anyNA(data),
    identical(setdiff(names(data), c("name", "Regulated", "weight")), predictors),
    all(vapply(data[predictors], function(x) all(is.finite(x)), logical(1))))
  if (weighted) stopifnot(all(is.finite(data$weight)), all(data$weight > 0))
  saved <- read.delim(file.path(figure, if (weighted) "1d" else "1c", "statistics.tsv"))
  if (!weighted) saved <- saved[saved$group_id==group, ]
  saved <- saved[match(predictors, saved$model_id), ]
  comparisons <- combn(predictors, 2, simplify=FALSE)
  cache <- if (weighted && !pilot) {
    file.path(figure, "analysis/heldout_pvalues_20261029/paired_bootstrap.rds")
  } else file.path(out, paste0("k562_", group, "_paired_bootstrap.rds"))
  group_start <- proc.time()[["elapsed"]]
  reused <- !pilot && file.exists(cache)
  if (reused) {
    message(group, ": reusing paired draws from ", cache)
    bs <- readRDS(cache)
    stopifnot(identical(bs$data, data), bs$R==iterations,
      bs$sim=="ordinary", bs$stype=="i")
  } else {
    message(group, ": computing ", iterations, " paired draws for ", length(predictors), " predictors")
    set.seed(42)
    bs <- boot(data, statistic=calculate_performance, metric="auprc", R=iterations,
      thresholds=NULL, weighted=weighted, parallel="multicore", ncpus=2)
  }
  colnames(bs$t) <- names(bs$t0)
  stopifnot(all(is.finite(bs$t)), max(abs(bs$t0[predictors]-saved$auprc)) < 1e-12)
  if (pilot) {
    indices <- boot.array(bs, indices=TRUE)[1, ]
    expected <- calc_delta_performance(data, indices, "auprc", NULL, comparisons, weighted)
    observed <- vapply(comparisons, function(pair) bs$t[1,pair[1]]-bs$t[1,pair[2]], numeric(1))
    stopifnot(max(abs(expected-observed)) < 1e-12)
    message(group, ": pilot passed point estimates and all paired differences; ",
      round(proc.time()[["elapsed"]]-group_start, 2), " seconds")
    next
  }
  if (!reused) saveRDS(bs, cache)
  draw_data <- data.frame(bootstrap_id=seq_len(iterations), bs$t, check.names=FALSE)
  write.table(draw_data, file.path(out, paste0(group, "_auprc_draws.tsv")),
    sep="\t", quote=FALSE, row.names=FALSE)
  for (model in predictors) {
    j <- match(model, names(bs$t0))
    ci <- boot.ci(bs, conf=.95, type="perc", index=j)$percent[1,4:5]
    stopifnot(max(abs(ci-c(saved$ci_lower[j],saved$ci_upper[j]))) < 1e-12)
  }
  historical <- switch(group,
    all="k562_pvalues_20261031", `100kb_1mb`="k562_100kb_1mb_pvalues_20261031",
    heldout="heldout_pvalues_20261029", NULL)
  if (!is.null(historical)) {
    old <- readRDS(file.path(figure, "analysis", historical, "paired_bootstrap.rds"))
    stopifnot(identical(old$data, data[,names(old$data)]))
    colnames(old$t) <- names(old$t0)
    stopifnot(max(abs(old$t-bs$t[,names(old$t0)])) < 1e-12)
  }
  result <- do.call(rbind, lapply(comparisons, function(pair) {
    delta <- bs
    delta$t0 <- unname(bs$t0[pair[1]]-bs$t0[pair[2]])
    delta$t <- matrix(bs$t[,pair[1]]-bs$t[,pair[2]], ncol=1)
    ci <- boot.ci(delta, conf=.95, type="perc")$percent[1,4:5]
    alpha <- seq(0, 1, by=1/iterations)
    bounds <- suppressWarnings(boot.ci(delta, conf=1-alpha, type="perc"))$percent[,4:5]
    excludes <- !(bounds[,1] <= 0 & bounds[,2] >= 0)
    raw <- if (any(excludes)) alpha[which(excludes)[1]] else 1
    data.frame(group_id=group, model_a=pair[1], model_b=pair[2],
      auprc_a=unname(bs$t0[pair[1]]), auprc_b=unname(bs$t0[pair[2]]),
      delta_auprc=delta$t0, ci_lower=ci[1], ci_upper=ci[2],
      p_raw=max(raw,1/iterations), below_resolution=raw < 1/iterations,
      n_pairs=nrow(data), n_positive=sum(data$Regulated=="TRUE"),
      n_negative=sum(data$Regulated=="FALSE"), weighted=weighted,
      n_bootstrap=iterations, seed=42L, correction="none")
  }))
  if (!is.null(historical)) {
    old_p <- read.delim(file.path(figure, "analysis", historical, "pvalues.tsv"))
    for (i in seq_len(nrow(old_p))) {
      a <- old_p$model_id[i]; b <- old_p$reference_id[i]
      same <- result$model_a==a & result$model_b==b
      reverse <- result$model_a==b & result$model_b==a
      row <- result[same | reverse, ]
      sign <- if (any(same)) 1 else -1
      expected_ci <- if (sign==1) c(old_p$ci_lower[i], old_p$ci_upper[i]) else -c(old_p$ci_upper[i], old_p$ci_lower[i])
      stopifnot(nrow(row)==1L, abs(row$delta_auprc-sign*old_p$delta_auprc[i]) < 1e-12,
        max(abs(c(row$ci_lower,row$ci_upper)-expected_ci)) < 1e-12,
        abs(row$p_raw-old_p$p_raw[i]) < 1e-12,
        identical(row$below_resolution, old_p$below_resolution[i]))
    }
  }
  all_results[[group]] <- result
  run_records[[group]] <- data.frame(group_id=group, reused=reused,
    seconds=proc.time()[["elapsed"]]-group_start, n_comparisons=nrow(result),
    input=input, input_md5=unname(tools::md5sum(input)), bootstrap_path=cache)
  write.table(result, file.path(out, paste0(group, "_pairwise.tsv")),
    sep="\t", quote=FALSE, row.names=FALSE)
  message(group, ": ", nrow(result), " comparisons passed; ",
    round(proc.time()[["elapsed"]]-group_start, 2), " seconds")
}
if (!pilot) {
  results <- do.call(rbind, all_results)
  stopifnot(nrow(results)==165L)
  write.table(results, file.path(out,"pairwise_statistics.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
  write.table(do.call(rbind,run_records), file.path(out,"execution.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
  versions <- c(R=as.character(getRversion()), vapply(c("boot", "yardstick", "caTools"),
    function(p) as.character(packageVersion(p)), character(1)))
  write.table(data.frame(package=names(versions),version=versions), file.path(out,"versions.tsv"),
    sep="\t", quote=FALSE, row.names=FALSE)
}
message("Finished in ", round(proc.time()[["elapsed"]]-started, 2), " seconds")
