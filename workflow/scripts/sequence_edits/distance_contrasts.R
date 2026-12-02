#!/usr/bin/env Rscript
# Proximal-minus-distal Pearson r and Lin's CCC contrasts on the pooled
# THP-1 CAGE cohort (Figure 1e-g). Edits are resampled with replacement within
# distance groups (boot strata), predictions held fixed; two-sided P values
# invert percentile intervals. Port of the research script
# figures/figure_1/scripts/compute_expression_distance_pvalues.R.
#
# Rscript distance_contrasts.R --pooled pooled_edits.tsv --statistics statistics.tsv \
#   --out-dir results/sequence_edits/distance_contrasts [--iterations 10000] [--seed 42]
# Resampling is serial: boot's multicore mode uses different random streams.
suppressPackageStartupMessages(library(boot))

args <- commandArgs(trailingOnly = TRUE)
option <- function(name, default = NULL) {
  hit <- which(args == paste0("--", name))
  if (length(hit)) args[hit + 1] else default
}
pooled_path <- option("pooled")
statistics_path <- option("statistics")
out <- option("out-dir")
iterations <- as.integer(option("iterations", "10000"))
seed <- as.integer(option("seed", "42"))
models <- strsplit(option("series", "cerberus_cage,ag_cage,ag2_cage"), ",")[[1]]
panels <- strsplit(option("panels", "1e,1f,1g"), ",")[[1]]
stopifnot(!is.null(pooled_path), !is.null(statistics_path), !is.null(out), length(models) == length(panels))
metrics <- c("pearson_r", "ccc")
keys <- unlist(lapply(models, function(model) paste(model, metrics, sep = ".")))

columns <- c("study", "edit_id", "distance_group", "observed_percent", models)
data <- read.delim(pooled_path, check.names = FALSE)[, columns]
stopifnot(!anyDuplicated(data[, c("study", "edit_id")]), !anyNA(data),
          all(vapply(data[c("observed_percent", models)], function(x) all(is.finite(x)), logical(1))))
n_proximal <- sum(data$distance_group == "Proximal")
n_distal <- sum(data$distance_group == "Distal")
data$distance_group <- factor(data$distance_group, levels = c("Proximal", "Distal"))

calculate_metrics <- function(data) {
  values <- unlist(lapply(models, function(model) {
    x <- data$observed_percent
    y <- data[[model]]
    mx <- mean(x)
    my <- mean(y)
    vx <- mean((x - mx)^2)
    vy <- mean((y - my)^2)
    stopifnot(vx > 0, vy > 0)
    c(pearson_r = cor(x, y), ccc = 2 * mean((x - mx) * (y - my)) / (vx + vy + (mx - my)^2))
  }))
  setNames(values, keys)
}

calculate_delta <- function(data, indices) {
  sampled <- data[indices, ]
  calculate_metrics(sampled[sampled$distance_group == "Proximal", ]) -
    calculate_metrics(sampled[sampled$distance_group == "Distal", ])
}

proximal <- calculate_metrics(data[data$distance_group == "Proximal", ])
distal <- calculate_metrics(data[data$distance_group == "Distal", ])
saved <- read.delim(statistics_path)
for (model in models) {
  for (metric in metrics) {
    key <- paste(model, metric, sep = ".")
    row <- saved$study == "pooled" & saved$series == model
    stopifnot(abs(proximal[key] - saved[row & saved$group == "Proximal", metric]) < 1e-12,
              abs(distal[key] - saved[row & saved$group == "Distal", metric]) < 1e-12)
  }
}

set.seed(seed)
started <- proc.time()[["elapsed"]]
message("Computing ", iterations, " edit bootstrap resamples within proximal/distal groups")
bs <- boot(data, statistic = calculate_delta, R = iterations, strata = data$distance_group,
           parallel = "no", ncpus = 1)
colnames(bs$t) <- keys
stopifnot(all(is.finite(bs$t)), max(abs(bs$t0 - (proximal - distal))) < 1e-12)
indices <- boot.array(bs, indices = TRUE)
check_rows <- seq_len(min(iterations, 50L))
for (i in check_rows) {
  sample <- data[indices[i, ], ]
  stopifnot(sum(sample$distance_group == "Proximal") == n_proximal,
            sum(sample$distance_group == "Distal") == n_distal)
}

dir.create(out, showWarnings = FALSE, recursive = TRUE)
write.table(bs$t, file.path(out, "delta_draws.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
results <- lapply(seq_along(keys), function(i) {
  delta <- bs
  delta$t0 <- unname(bs$t0[i])
  delta$t <- matrix(bs$t[, i], ncol = 1)
  ci <- boot.ci(delta, conf = .95, type = "perc")$percent[1, 4:5]
  alpha <- seq(0, 1, by = 1 / iterations)
  bounds <- suppressWarnings(boot.ci(delta, conf = 1 - alpha, type = "perc"))$percent[, 4:5]
  excludes <- !(bounds[, 1] <= 0 & bounds[, 2] >= 0)
  raw <- if (any(excludes)) alpha[which(excludes)[1]] else 1
  data.frame(panel = panels[(i + 1) %/% 2], model_id = models[(i + 1) %/% 2],
             metric = metrics[(i - 1) %% 2 + 1], proximal = unname(proximal[i]), distal = unname(distal[i]),
             delta_proximal_minus_distal = delta$t0, ci_lower = ci[1], ci_upper = ci[2],
             p_raw = max(raw, 1 / iterations), below_resolution = raw < 1 / iterations,
             n_proximal = n_proximal, n_distal = n_distal, n_bootstrap = iterations,
             seed = seed, resampling_unit = "edit",
             strata = "distance group", studies = "Variant-EFFECTS and SWAP-seq pooled",
             method = "Two-sided percentile-bootstrap confidence-interval inversion")
})
results <- do.call(rbind, results)
results$family <- "PPIF_proximal_minus_distal"
results$n_tests <- nrow(results)
results$correction <- "Benjamini-Hochberg"
results$p_adj_bh <- p.adjust(results$p_raw, method = "BH")
write.table(results, file.path(out, "pvalues.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
versions <- data.frame(package = c("R", "boot"),
                       version = c(as.character(getRversion()), as.character(packageVersion("boot"))))
write.table(versions, file.path(out, "versions.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(results[, c("model_id", "metric", "proximal", "distal", "ci_lower", "ci_upper", "p_raw")], row.names = FALSE)
message("Elapsed seconds: ", round(proc.time()[["elapsed"]] - started, 2))
