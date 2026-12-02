# Check of the dmc1 gain count (27 in gainloss_counts.tsv, 22+6=28 in the edge table). Run from analysis/pathway_census: Rscript this.R. Output: results/gainloss/dna_repair/dmc1_check.txt
suppressPackageStartupMessages(library(ape))
source("bin/gainloss_lib.R")
pd <- "results/gainloss/dna_repair/dna_repair_hr"
prim <- readRDS(file.path(pd, "primary.rds"))
cal <- read.delim(file.path(pd, "calls.tsv"), stringsAsFactors = FALSE, check.names = FALSE)
st <- function(s) { v <- suppressWarnings(as.numeric(cal[[s]])); names(v) <- cal$locustag; v }
steps <- prim$steps
cat("steps:", steps, "\n")
for (s in steps) cat(s, "NA tips:", sum(is.na(st(s))), "\n")
rt <- prim$tree; tc <- prim$common_tree
cat("rooted tree tips", Ntip(rt), "common tips", Ntip(tc), "\n")
v <- st("dmc1")
pr <- prune_to_data(rt, v)
cat("step tree tips", Ntip(pr$tree), "\n")
cat("same tip set:", setequal(pr$tree$tip.label, tc$tip.label), "\n")
for (seed in 1:5) { set.seed(seed)
  f1 <- asr_binary(pr$tree, pr$states, "ARD", Ntrials = 5); e1 <- summarise_events(call_events(pr$tree, f1$p1))
  vc <- v[tc$tip.label]; f2 <- asr_binary(tc, vc, "ARD", Ntrials = 5); e2 <- summarise_events(call_events(tc, f2$p1))
  cat(sprintf("seed %d step-tree: loglik %.4f r01 %.5f r10 %.5f gains %d losses %d unc %d | common-tree: loglik %.4f r01 %.5f r10 %.5f gains %d losses %d unc %d\n", seed,
   f1$loglik, f1$rate_01, f1$rate_10, e1$gains, e1$losses, e1$uncertain, f2$loglik, f2$rate_01, f2$rate_10, e2$gains, e2$losses, e2$uncertain)) }
# tree identical?
cat("edge identical:", identical(pr$tree$edge, tc$edge), " all.equal tree:", isTRUE(all.equal(pr$tree$edge.length, tc$edge.length)), "\n")
