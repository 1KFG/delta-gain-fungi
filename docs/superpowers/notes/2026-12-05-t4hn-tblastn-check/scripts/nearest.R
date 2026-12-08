suppressMessages(library(ape))
t <- read.tree("placement.treefile")
refs <- c("Q9HFV6","E9QUT3","W3XAA0","F8WTI4","A7DWM4")
cand <- sub("\\|.*","", read.table("strong.tsv",sep="\t")$V1)
tips <- t$tip.label; ids <- sub("\\|.*","",tips)
D <- cophenetic.phylo(t)
ref_t <- tips[ids %in% refs]
cat("tree tips", length(tips), " is.rooted:", is.rooted(t), "\n")
for (cid in cand) {
  ct <- tips[ids == cid]
  d <- D[ct, ref_t]
  nr <- names(which.min(d))
  mrca <- getMRCA(t, c(ct, nr))
  cl <- extract.clade(t, mrca)$tip.label
  cl_ids <- sub("\\|.*","", cl)
  nonref <- sum(!cl_ids %in% c(refs, cand))
  cat(sprintf("%s nearest ref %s dist %.3f; smallest clade with it: %d tips, %d non-ref non-candidate tips, refs inside: %d\n",
      cid, sub("\\|.*","",nr), min(d), length(cl), nonref, sum(cl_ids %in% refs)))
}
