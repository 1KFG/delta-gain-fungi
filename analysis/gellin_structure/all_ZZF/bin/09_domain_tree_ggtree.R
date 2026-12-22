#!/usr/bin/env Rscript
# ggtree figures of the 678-domain Gll tree (IQ-TREE, domain_alignment/tree/gll_domains.treefile).
# Run from analysis/gellin_structure/all_ZZF:  Rscript bin/09_domain_tree_ggtree.R
# Writes figures/gll_domain_tree/{A_ring,B_unrooted,C_rect_*}.{pdf,png}.
# The tree has no outgroup. The ring and rectangular views are midpoint-rooted (phangorn::midpoint) for display only; the unrooted view needs no root.
suppressPackageStartupMessages({library(ape);library(phangorn);library(ggtree);library(ggplot2);library(dplyr);library(ggnewscale);library(viridisLite);library(patchwork)})
R <- "domain_alignment/"; out <- "figures/gll_domain_tree/"
tr <- read.tree(paste0(R,"tree/gll_domains.treefile"))
tr$node.label <- suppressWarnings(as.numeric(sub(".*/","",tr$node.label)))     # keep UFBoot of "SH-aLRT/UFBoot"
trr <- phangorn::midpoint(tr, node.labels="support"); trr <- ladderize(trr)
idx <- read.delim(paste0(R,"tree/domain_index.tsv"), stringsAsFactors=FALSE)
dp  <- read.delim(paste0(R,"diphe_scores.tsv"), stringsAsFactors=FALSE)
dp$tip <- paste0(dp$taxon,"_at_",dp$from,"-",dp$to)
md <- idx %>% left_join(dp %>% select(tip,subphylum,call), by="tip")
stopifnot(!anyNA(md$subphylum), all(trr$tip.label %in% md$tip))
sub_short <- c(Mucoromycotina="Mucoromycotina", Mortierellomycotina="Mortierellomycotina", Chytridiomycotina="Chytridiomycotina")
md <- md %>% mutate(
  Subphylum = factor(subphylum, levels=names(sub_short)),
  Domain = factor(paste0("d",domain_n), levels=paste0("d",1:10)),
  Motif = factor(case_when(call=="FF"~"F-F", call=="di-aromatic"~"other di-aromatic", call=="deleted"~"deleted", call=="truncated"~"domain ends before motif", TRUE~"other (none/partial)"),
                 levels=c("F-F","other di-aromatic","deleted","domain ends before motif","other (none/partial)")),
  genus = sapply(strsplit(protein,"_"), function(x) x[3]),
  lab = paste0(genus," ",sub("^F[0-9A-F]{7}_","",sub("^(F[0-9A-F]{7}_[0-9]+)_.*","\\1",protein))," ",Domain,"/",n_domains))
rownames(md) <- md$tip
pcol <- c(Mucoromycotina="#555555", Mortierellomycotina="#009E73", Chytridiomycotina="#D55E00")
dcol <- setNames(viridis(10, option="D", end=0.95), paste0("d",1:10))
mcol <- c("F-F"="#d62728","other di-aromatic"="#ff9f1c","deleted"="white","domain ends before motif"="#bbbbbb","other (none/partial)"="#f2f2f2")
sup <- function(p){ p$data$sup <- ifelse(!p$data$isTip, suppressWarnings(as.numeric(p$data$label)), NA); p }

# ---- A: ring, comparable to Figure 5 of the chytrid-vs-Mucor report (inner ring subphylum, then domain number, then motif call)
ring <- function(tree, file, title, w=12, h=12){
  H <- max(node.depth.edgelength(tree))
  p <- sup(ggtree(tree, layout="circular", size=0.2)) +
       geom_point2(aes(subset=!isTip & !is.na(sup) & sup>=95), size=0.5, colour="black") +
       geom_tiplab(aes(label=""), align=TRUE, linetype="dotted", linesize=0.05, offset=0.002*H)
  d1 <- md[tree$tip.label,"Subphylum",drop=FALSE]; colnames(d1) <- "Subphylum"
  d2 <- md[tree$tip.label,"Domain",drop=FALSE];    colnames(d2) <- "Domain number"
  d3 <- md[tree$tip.label,"Motif",drop=FALSE];     colnames(d3) <- "F-F motif (cols 113-114)"
  p <- gheatmap(p, d1, offset=0.02*H, width=0.06, colnames=FALSE, color=NA) + scale_fill_manual(values=pcol, name="Subphylum\n(inner ring)", drop=FALSE, guide=guide_legend(order=3)) + new_scale_fill()
  p <- gheatmap(p, d2, offset=0.11*H, width=0.06, colnames=FALSE, color=NA) + scale_fill_manual(values=dcol, breaks=paste0("d",1:10), name="Domain number\n(middle ring)", guide=guide_legend(order=2)) + new_scale_fill()
  p <- gheatmap(p, d3, offset=0.20*H, width=0.06, colnames=FALSE, color="grey85") + scale_fill_manual(values=mcol, name="F-F motif, match cols 113-114\n(outer ring)", drop=FALSE, guide=guide_legend(order=1))
  p <- p + labs(title=title, subtitle="Black dots: UFBoot >= 95. Rings, inside to outside: subphylum, domain number, F-F call. No outgroup: midpoint root, for display only.") +
       theme(plot.title=element_text(size=13), plot.subtitle=element_text(size=8), legend.position="right")
  ggsave(paste0(out,file,".pdf"), p, width=w, height=h, bg="white"); ggsave(paste0(out,file,".png"), p, width=w, height=h, dpi=150, bg="white")
}
ring(trr, "A_ring_678_domains", "Figure 10. Gll domains (678) from 87 gellin-like proteins, IQ-TREE ML")

# ---- B: unrooted (equal-angle), tips coloured by domain number, shape by subphylum
tu <- ladderize(tr)
pb <- ggtree(tu, layout="equal_angle", size=0.15)
pb$data <- left_join(pb$data, md %>% select(tip,Subphylum,Domain,Motif,genus,lab), by=c("label"="tip"))
pb <- pb + geom_tippoint(aes(colour=Domain, shape=Subphylum), size=1.6, na.rm=TRUE) +
  geom_point2(aes(subset=isTip & Motif=="F-F"), shape=21, size=2.8, stroke=0.4, fill=NA, colour="#d62728") +
  geom_point2(aes(subset=isTip & genus=="Nowakowskiella"), shape=0, size=3.4, stroke=0.7, colour="black") +
  geom_text(aes(subset=isTip & Subphylum=="Chytridiomycotina", label=lab), size=2.0, hjust=-0.08, colour="black", check_overlap=TRUE) +
  scale_colour_manual(values=dcol, breaks=paste0("d",1:10), name="Domain number") + scale_shape_manual(values=c(Mucoromycotina=16, Mortierellomycotina=17, Chytridiomycotina=15), name="Subphylum") +
  labs(title="Figure 11. Gll domains (678): unrooted tree", subtitle="Tip colour = domain number; shape = subphylum; red ring = F-F at match columns 113-114. Chytrid tips are labelled; open black squares mark the 11 Nowakowskiella domains.") + theme(plot.subtitle=element_text(size=8))
ggsave(paste0(out,"B_unrooted_678_domains.pdf"), pb, width=11, height=10, bg="white"); ggsave(paste0(out,"B_unrooted_678_domains.png"), pb, width=11, height=10, dpi=150, bg="white")

# ---- C: rectangular zooms with every tip labelled (sub-trees of the midpoint-rooted tree, in plot order)
rect <- function(tips, file, title, h){
  t2 <- keep.tip(trr, tips); t2 <- ladderize(t2)
  p <- sup(ggtree(t2, size=0.25))
  p$data <- left_join(p$data, md %>% select(tip,Subphylum,Domain,Motif,lab), by=c("label"="tip"))
  p <- p + geom_point2(aes(subset=!isTip & !is.na(sup) & sup>=95), size=0.7, colour="black") +
    geom_tiplab(aes(label=lab, colour=Domain), size=2.1, offset=0.01, align=FALSE, show.legend=FALSE) + geom_point(aes(x=NA,y=NA,colour=Domain), na.rm=TRUE, size=2) +
    geom_tippoint(aes(subset=isTip & Motif=="F-F"), shape=21, size=1.6, fill="#d62728", colour="black", stroke=0.2) +
    scale_colour_manual(values=dcol, breaks=paste0("d",1:10), name="Domain number", drop=FALSE) +
    labs(title=title, subtitle="Label = genus, protein number, domain number / domains in protein. Red dot: F-F pair. Black node dot: UFBoot >= 95. Sub-tree of the midpoint-rooted tree.") +
    theme(plot.subtitle=element_text(size=8), legend.position="top") + xlim(NA, max(p$data$x)*1.45)
  ggsave(paste0(out,file,".pdf"), p, width=9, height=h, bg="white", limitsize=FALSE); ggsave(paste0(out,file,".png"), p, width=9, height=h, dpi=110, bg="white", limitsize=FALSE)
}
ord <- trr$tip.label                        # ladderized plot order
for (g in c("Chytridiomycotina","Mortierellomycotina")) { tp <- ord[md[ord,"subphylum"]==g]; rect(tp, paste0("C_rect_",g), paste0("Gll domains: ",g," (n=",length(tp),")"), max(5, 0.115*length(tp)+2)) }
tp <- ord[md[ord,"subphylum"]=="Mucoromycotina"]; k <- 3; parts <- split(tp, cut(seq_along(tp), k, labels=FALSE))
for (i in seq_along(parts)) rect(parts[[i]], paste0("C_rect_Mucoromycotina_part",i,"of",k), paste0("Gll domains: Mucoromycotina part ",i," of ",k," (n=",length(parts[[i]]),", plot order)"), 0.115*length(parts[[i]])+2)
cat("done\n"); print(table(md$Subphylum))
