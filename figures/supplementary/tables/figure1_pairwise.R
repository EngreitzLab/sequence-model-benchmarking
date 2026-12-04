# Pairwise differences and score correlations from the plotted Figure 1 cohorts.
args <- commandArgs(trailingOnly=TRUE)
analysis <- args[1]
model_labels <- c(
  ag2_rna_gradient="AlphaGenome 2 RNA-gradient", ag2_permutation="AlphaGenome 2 permutation",
  ag_rna_gradient_dual="AlphaGenome RNA-gradient", ag_permutation_midpoint="AlphaGenome permutation",
  cerberus_rna_gradient="Cerberus RNA-gradient", cerberus_permutation="Cerberus permutation",
  re2g_extended="ENCODE-rE2G Extended", re2g_dnase="ENCODE-rE2G DNase",
  abc_extended="ABC (A = DNase x H3K27ac, C = ENCODE Hi-C)", abc_dnase="ABC (A = DNase, C = Average Hi-C)", distance_to_tss="Distance to TSS"
)
group_labels <- c(all="All distances", "0_20kb"="0-20 kb", "20_100kb"="20-100 kb",
                  "100kb_plus"="At least 100 kb")

interval_test <- function(difference, draws) {
  n <- length(draws)
  boot_difference <- structure(list(t0=difference, t=matrix(draws), R=n, call=quote(boot())),
                               class="boot")
  ci <- boot::boot.ci(boot_difference, conf=.95, type="perc")$percent[1,4:5]
  alpha <- seq(0, 1, by=1/n)
  limits <- suppressWarnings(boot::boot.ci(boot_difference, conf=1-alpha, type="perc"))$percent[,4:5]
  excluded <- which(limits[,1] > 0 | limits[,2] < 0)
  p <- if (length(excluded)) alpha[excluded[1]] else 1
  data.frame(delta_auprc=difference, ci_lower=ci[1], ci_upper=ci[2],
             p_raw=max(1/n,p), below_resolution=p < 1/n)
}

build_group <- function(cohort, group) {
  path <- file.path(analysis, cohort, group)
  read <- function(name) read.delim(file.path(path,name), check.names=FALSE)
  obs <- read("metric_input.tsv")
  stats <- read("statistics.tsv")
  draws <- read("auprc_draws.tsv")
  weighted <- "weight" %in% names(obs)
  pos <- as.logical(obs$Regulated)
  models <- intersect(names(model_labels), names(draws))
  stopifnot(!anyNA(pos), !anyDuplicated(obs$name), all(is.finite(as.matrix(obs[models]))),
            setequal(models,stats$id), setequal(models,names(draws)), nrow(draws)==10000L,
            all(stats$n_pairs==nrow(obs)), all(stats$n_positive==sum(pos)),
            weighted==(cohort=="heldout"))
  estimates <- setNames(stats$full,stats$id)
  scores <- obs[models]
  pearson <- cor(scores)
  spearman <- cor(scores, method="spearman")
  pearson_pos <- cor(scores[pos,])
  spearman_pos <- cor(scores[pos,], method="spearman")
  published <- if (file.exists(file.path(path,"pvalues.tsv"))) read("pvalues.tsv") else NULL
  panel <- if (cohort=="heldout") "1d / S1c,d" else if (group=="all") "1b" else "1c distal"
  pairs <- combn(models,2,simplify=FALSE)
  rows <- lapply(pairs,function(pair) {
    a <- pair[1]; b <- pair[2]
    hit <- which((published$model_id==a & published$reference_id==b) |
                 (published$model_id==b & published$reference_id==a))
    if (length(hit)) {
      stopifnot(length(hit)==1L)
      test <- published[hit,]
      a <- test$model_id; b <- test$reference_id
      stopifnot(abs(test$auprc-estimates[a])<1e-14, abs(test$reference_auprc-estimates[b])<1e-14)
    } else {
      test <- interval_test(unname(estimates[a]-estimates[b]),draws[[a]]-draws[[b]])
    }
    data.frame(
      Cohort=cohort, "Distance group"=unname(group_labels[group]),
      "Predictor A"=unname(model_labels[a]), "Predictor B"=unname(model_labels[b]),
      "AUPRC A"=unname(estimates[a]), "AUPRC B"=unname(estimates[b]),
      "AUPRC difference (A - B)"=test$delta_auprc, "95% CI lower"=test$ci_lower,
      "95% CI upper"=test$ci_upper, "P value (unadjusted)"=test$p_raw,
      "P value display"=if (test$below_resolution) "<0.0001" else sprintf("%.4f",test$p_raw),
      "Below P-value resolution"=if (test$below_resolution) "Yes" else "No",
      "BH-adjusted P value"=if (length(hit)) test$p_adj_bh else NA_real_,
      "BH-adjusted P value display"=NA_character_,
      "Tests in BH family"=if (length(hit)) test$n_tests else NA_integer_,
      "Comparison family"=if (length(hit)) paste("Figure",panel) else "Additional pairwise comparisons",
      Links=nrow(obs), "Positive links"=sum(pos), "Negative links"=sum(!pos),
      "Case weighted"=if (weighted) "Yes" else "No", "Bootstrap draws"=nrow(draws),
      Seed=42L, "Multiple-testing correction"="Benjamini-Hochberg",
      "Pearson r (all links)"=pearson[a,b], "Spearman rho (all links)"=spearman[a,b],
      "Pearson r (positive links)"=pearson_pos[a,b], "Spearman rho (positive links)"=spearman_pos[a,b],
      "Correlation case weighted"="No",check.names=FALSE)
  })
  result <- do.call(rbind,rows)
  extra <- is.na(result[["BH-adjusted P value"]])
  stopifnot(sum(!extra)==NROW(published))
  result[["BH-adjusted P value"]][extra] <- p.adjust(result[["P value (unadjusted)"]][extra],"BH")
  result[["Tests in BH family"]][extra] <- sum(extra)
  q <- result[["BH-adjusted P value"]]
  result[["BH-adjusted P value display"]] <- ifelse(result[["Below P-value resolution"]]=="Yes",
      paste0("<=",sprintf("%.6f",ceiling(q*1e6)/1e6)),sprintf("%.6g",q))
  result
}

k562 <- lapply(names(group_labels),function(group) build_group("k562",group))
tables <- do.call(rbind,c(k562,list(build_group("heldout","all"))))
write.table(tables,stdout(),sep="\t",quote=FALSE,row.names=FALSE)
