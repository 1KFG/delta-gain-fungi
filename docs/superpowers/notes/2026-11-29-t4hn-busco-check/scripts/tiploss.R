suppressPackageStartupMessages(library(ape))
u <- readRDS("f0/primary.rds"); tr <- u$common_tree
ee <- read.delim("f0/edge_events_primary.tsv", stringsAsFactors=FALSE)
n <- Ntip(tr); ee <- ee[ee$child <= n,]; ee$locustag <- tr$tip.label[ee$child]
write.table(ee[,c("locustag", grep("_event$", names(ee), value=TRUE))], "tip_events.tsv", sep="\t", quote=FALSE, row.names=FALSE)
cat(n, nrow(ee), "\n")
