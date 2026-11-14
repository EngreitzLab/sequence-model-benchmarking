#!/usr/bin/env Rscript
# AUPRC point estimates and paired target-gene bootstrap draws with the
# vendored CRISPR_comparison estimator (calculate_performance_one_pred).
#
# Usage:
#   Rscript auprc_bootstrap.R <input.tsv> <out_dir> <iterations> <seed> [group_column|-] [picks]
#
# <input.tsv> needs Regulated (TRUE/FALSE), gene_id, one or more score__*
# columns and optionally rna__* columns. Every score__ column is evaluated
# on the same rows; rna__ columns are averaged over the same rows.
# With group_column, each group is analysed separately and the RNG is
# re-seeded with <seed> at the start of each group (as in the paper runs).
# iterations = 0 writes point estimates only.
#
# Bootstrap: clusters are split(row, gene_id) (genes in sorted order); each
# draw is sample.int(n_genes, n_genes, replace = TRUE) and keeps every row of
# each sampled gene with multiplicity.
#
# Outputs in <out_dir>: auprc_points.tsv, bootstrap_draws.tsv (if iterations > 0) and,
# with the literal sixth argument "picks", bootstrap_picks.tsv (sampled gene IDs per draw).
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(tibble); library(rlang)
  library(data.table); library(ROCR); library(caTools); library(yardstick)
})
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) >= 4)
input <- args[1]; out_dir <- args[2]
iterations <- as.integer(args[3]); seed <- as.integer(args[4])
group_col <- if (length(args) >= 5 && args[5] != "-") args[5] else NA_character_
write_picks <- length(args) >= 6 && args[6] == "picks"
script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))))
common_dir <- file.path(dirname(script_dir), "common")
source(file.path(common_dir, "load_crispr_comparison.R"))
load_crispr_comparison(common_dir)
invisible(Sys.setlocale("LC_COLLATE", "C"))

d <- read.delim(input, check.names = FALSE, colClasses = c(gene_id = "character"))
d$Regulated <- factor(toupper(as.character(d$Regulated)), levels = c("FALSE", "TRUE"))
stopifnot(!anyNA(d$Regulated), !anyNA(d$gene_id))
preds <- grep("^score__", names(d), value = TRUE)
rnas <- grep("^rna__", names(d), value = TRUE)
stopifnot(length(preds) > 0, !anyNA(d[preds]))
evaluate <- function(x) {
  auprc <- vapply(preds, function(p) calculate_performance_one_pred(x, p, NA_real_, "auprc", FALSE), numeric(1))
  if (length(rnas)) c(auprc, colMeans(x[rnas])) else auprc
}
groups <- if (is.na(group_col)) list(all = seq_len(nrow(d))) else split(seq_len(nrow(d)), d[[group_col]])
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
points <- list(); draws <- list(); pick_rows <- list()
for (g in names(groups)) {
  x <- d[groups[[g]], , drop = FALSE]
  full <- evaluate(x)
  points[[g]] <- data.frame(group = g, series_id = names(full), estimate = unname(full),
                            n = nrow(x), n_positive = sum(x$Regulated == "TRUE"),
                            n_genes = length(unique(x$gene_id)))
  if (iterations > 0) {
    clusters <- split(seq_len(nrow(x)), x$gene_id)
    set.seed(seed)
    picks <- replicate(iterations, sample.int(length(clusters), length(clusters), replace = TRUE),
                       simplify = FALSE)
    values <- t(vapply(picks, function(p) evaluate(x[unlist(clusters[p], use.names = FALSE), , drop = FALSE]), full))
    stopifnot(all(is.finite(values)))
    draws[[g]] <- data.frame(group = g, replicate = seq_len(iterations), values, check.names = FALSE)
    if (write_picks) {
      pick_rows[[g]] <- data.frame(group = g, replicate = seq_len(iterations),
                                   genes = vapply(picks, function(p) paste(names(clusters)[p], collapse = ","), ""))
    }
  }
  message(g, ": ", nrow(x), " rows; ", iterations, " draws")
}
exact <- function(frame) {
  for (column in names(frame)) {
    if (is.double(frame[[column]])) frame[[column]] <- sprintf("%.17g", frame[[column]])
  }
  frame
}
write.table(exact(bind_rows(points)), file.path(out_dir, "auprc_points.tsv"), sep = "\t",
            row.names = FALSE, quote = FALSE)
if (iterations > 0) {
  write.table(exact(bind_rows(draws)), file.path(out_dir, "bootstrap_draws.tsv"), sep = "\t",
              row.names = FALSE, quote = FALSE)
}
if (write_picks) {
  write.table(bind_rows(pick_rows), file.path(out_dir, "bootstrap_picks.tsv"), sep = "\t",
              row.names = FALSE, quote = FALSE)
}
versions <- c(R = as.character(getRversion()),
              vapply(c("yardstick", "caTools", "dplyr", "ROCR"), function(p) as.character(packageVersion(p)), ""))
write.table(data.frame(package = names(versions), version = versions), file.path(out_dir, "r_versions.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
