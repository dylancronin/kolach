#!/usr/bin/env Rscript
# Reference q-values from R qvalue, using exactly the q-value section of anvi'o's
# anvi-script-enrichment-stats (max lambda, lambda 0.2 fallback, NA on failure).
# Input: TSV with columns case, qlambda (NA = default), p. Output: same rows + q, pi0.
args <- commandArgs(trailingOnly = TRUE)
d <- read.delim(args[1], stringsAsFactors = FALSE)
out <- list()
for (case in unique(d$case)) {
  sub <- d[d$case == case, ]
  p <- sub$p
  qlambda <- sub$qlambda[1]
  max_lambda <- if (!is.na(qlambda)) qlambda else min(0.95, max(p, na.rm = TRUE))
  if (max_lambda < 0.05) { sub$q <- "error"; sub$pi0 <- NA; out[[case]] <- sub; next }
  lambdas <- seq(0.05, max_lambda, 0.05)
  pi0_est <- try(qvalue::pi0est(p, lambda = lambdas, pi0.method = "smoother")$pi0, silent = TRUE)
  failed <- FALSE
  if ("try-error" %in% class(pi0_est)) {
    lambdas <- 0.2
    pi0_est <- try(qvalue::pi0est(p, lambda = lambdas, pi0.method = "smoother")$pi0, silent = TRUE)
    if ("try-error" %in% class(pi0_est)) failed <- TRUE
  }
  if (failed) { sub$q <- NA; sub$pi0 <- NA }
  else {
    sub$q <- qvalue::qvalue(p = p, lambda = lambdas, pi0.method = "smoother", lfdr.out = FALSE)$qvalues
    sub$pi0 <- pi0_est
  }
  out[[case]] <- sub
}
write.table(do.call(rbind, out), args[2], sep = "\t", quote = FALSE, row.names = FALSE)
