# Feasibility probe: draws needed for one prevalence-matched simulation per step (max 2e6 draws), under the model of the null.
# Usage: Rscript bin/probe_matched_null.R <set dir name under results/gainloss> [step1,step2 simulated under ER]
suppressPackageStartupMessages(library(ape))
a <- commandArgs(TRUE)
here <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(here, "gainloss_lib.R")); source(file.path(here, "gainloss_null_lib.R")); source(file.path(here, "gainloss_null_models.R"))
force <- if (length(a) > 1) strsplit(a[2], ",")[[1]] else character(0)
G <- file.path(dirname(here), "results/gainloss", a[1])
prim <- readRDS(file.path(G, "primary.rds")); tree <- prim$common_tree; cal <- read.delim(file.path(G, "calls.tsv"), stringsAsFactors = FALSE)
p <- fit_params_by_aic(tree, cal, prim$steps, force); print(p)
set.seed(1)
for (k in seq_len(nrow(p))) { t0 <- proc.time()[["elapsed"]]
  r <- tryCatch(simulate_binary_matched(tree, p$r01[k], p$r10[k], p$n_present[k], 0.1, "stationary"), error = function(e) NULL)
  cat(p$step[k], p$model[k], "draws:", if (is.null(r)) "FAILED (2e6)" else r$draws, " secs:", round(proc.time()[["elapsed"]] - t0, 1), "\n") }
