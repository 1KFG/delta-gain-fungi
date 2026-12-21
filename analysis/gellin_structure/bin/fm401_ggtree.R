#!/usr/bin/env Rscript
# ggtree circular view of fm401/fm401.treefile (401 Gll domains, FoldMason structure alignment). Run from analysis/gellin_structure.
# Same layout and colours as tree8_ggtree.R. Writes figures/out/fig9_fm401_ggtree_circular.{png,pdf}.
suppressPackageStartupMessages({library(ape);library(ggtree);library(ggplot2);library(dplyr);library(ggnewscale);library(viridisLite)})
tr <- read.tree("fm401/fm401.treefile")
map <- read.delim("fm401/id_map.tsv", stringsAsFactors=FALSE)
tr$tip.label <- map$original_id[match(tr$tip.label, map$safe_id)]
md <- read.delim("tree9/domains.tsv", stringsAsFactors=FALSE)
stopifnot(!any(is.na(tr$tip.label)), all(tr$tip.label %in% md$id), length(tr$tip.label)==nrow(md))
og <- tr$tip.label[startsWith(tr$tip.label,"OUT_EparNG")]
tr <- root(tr, outgroup=og, resolve.root=TRUE, edgelabel=TRUE)   # edgelabel keeps UFBoot values on the right edges
tr <- ladderize(tr)
code <- c(Mucoromycota="Muc", Mortierellomycota="Mort", Chytridiomycota="Chy", outgroup="OUT")
md <- md %>% mutate(
  sp = sapply(strsplit(sub(" \\(.*","",species)," "), function(x) if(length(x)>1) paste0(substr(x[1],1,1),". ",x[2]) else x[1]),
  prot = ifelse(phylum=="outgroup","",sub("-T1","",sub(".*_","",protein))),
  dom = ifelse(phylum=="Chytridiomycota", ifelse(idx==0,"X",idx), idx),
  lab = paste0(code[phylum]," ",sp," ",prot," | ",dom,"/",n_in_protein),
  short = ifelse(phylum=="Chytridiomycota", paste0("d",dom), ""),
  Position = case_when(
    phylum=="Mucoromycota" & n_in_protein==10 ~ paste0("G",idx),
    phylum=="Mucoromycota" ~ "9-domain protein",
    TRUE ~ "not a Mucorales protein"),
  Phylum = factor(phylum, levels=c("Mucoromycota","Mortierellomycota","Chytridiomycota","outgroup")),
  chy = phylum=="Chytridiomycota")
stopifnot(!any(duplicated(md$lab)))
md$Position <- factor(md$Position, levels=c(paste0("G",1:10),"9-domain protein","not a Mucorales protein"))
pcol <- c(Mucoromycota="#555555", Mortierellomycota="#009E73", Chytridiomycota="#D55E00", outgroup="#0072B2")
poscol <- c(setNames(viridis(10, option="D", end=0.95), paste0("G",1:10)), "9-domain protein"="#d9d9d9", "not a Mucorales protein"="white")
d <- md %>% transmute(label=id, lab, short, Phylum, Position, chy)
sup_pts <- function(p){ s <- suppressWarnings(as.numeric(p$data$label)); p$data$sup <- ifelse(!p$data$isTip, s, NA); p }
# ---- circular
p0 <- ggtree(tr, layout="fan", open.angle=10, size=0.3) %<+% d
p0 <- sup_pts(p0)
p0 <- p0 + geom_nodepoint(data=function(x) subset(x, !is.na(sup) & sup>=95), size=0.5, colour="black") +
  geom_tiplab(aes(label=""), align=TRUE, linetype="dotted", linesize=0.08, offset=0.02)
rmax <- max(p0$data$x)
dfp <- data.frame(Phylum=d$Phylum, row.names=d$label)
p1 <- gheatmap(p0, dfp, offset=0.08, width=0.07, colnames=FALSE, color=NA) +
  scale_fill_manual(values=pcol, name="Phylum", drop=FALSE) + new_scale_fill()
dfq <- data.frame(Position=d$Position, row.names=d$label)
p1 <- gheatmap(p1, dfq, offset=0.08+0.07*rmax*1.0+0.15, width=0.07, colnames=FALSE, color=NA) +
  scale_fill_manual(values=poscol, name="Position\n(Mucorales 10-domain\nproteins)", drop=FALSE)
off2 <- 0.08+0.07*rmax*1.0+0.15; ring_end <- off2+0.07*rmax
# chytrid labels outside the outer ring. In this tree chytrid domains sit next to each other, so tips less than 3.5 degrees apart share one label
ct <- p0$data %>% filter(isTip, chy) %>% arrange(angle)
ct$grp <- cumsum(c(TRUE, diff(ct$angle) > 3.5))
lab <- ct %>% group_by(grp) %>% summarise(label=first(label), txt=paste(short, collapse=" "), .groups="drop")
# fan layout is drawn in polar coordinates: x = radius, y = tip position. Use the tip angle that ggtree stores; flip text on the left half so it reads upright.
bd <- ggplot_build(p1)$data
mx <- max(unlist(lapply(bd, function(d) if ("xmax" %in% names(d)) d$xmax else NA)), na.rm=TRUE)
cat("outer ring radius:", mx, "ring_end:", ring_end, "\n")
tp <- p0$data %>% filter(isTip) %>% select(label, y, angle)
lab <- lab %>% left_join(tp, by="label") %>% mutate(flip=angle>90 & angle<270, rot=ifelse(flip, angle+180, angle), hj=ifelse(flip, 1, 0), r=mx*1.02)
p1 <- p1 + geom_text(data=lab, aes(x=r, y=y, label=txt, angle=rot, hjust=hj),
                     size=3.6, colour="#D55E00", fontface="bold", inherit.aes=FALSE)
p1 <- p1 + expand_limits(x=mx*1.18) +
  theme(legend.position="right", legend.text=element_text(size=8), legend.title=element_text(size=9)) +
  labs(title="Gll domains (401), IQ-TREE ML on a FoldMason structure alignment, rooted on non-gellin ricin-B repeats",
       subtitle="Black dots: UFBoot >= 95. Inner ring: phylum. Outer ring: position G1-G10 (10-domain Mucorales proteins). Chytrid tips labelled d1-d7, dX.")
ggsave("figures/out/fig9_fm401_ggtree_circular.png", p1, width=13, height=11, dpi=200, bg="white")
ggsave("figures/out/fig9_fm401_ggtree_circular.pdf", p1, width=13, height=11, bg="white")
cat("done\n")
