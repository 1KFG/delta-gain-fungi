#!/usr/bin/env Rscript
# ggtree views of tree8/gll8.treefile (401 Gll domains). Run from analysis/gellin_structure.
# Writes tree8/gll8_ggtree_circular.{png,pdf} and tree8/gll8_ggtree_rect.{png,pdf}.
suppressPackageStartupMessages({library(ape);library(ggtree);library(ggplot2);library(dplyr);library(ggnewscale);library(viridisLite)})
tr <- read.tree("tree8/gll8.treefile")
md <- read.delim("tree8/domains.tsv", stringsAsFactors=FALSE)
stopifnot(all(tr$tip.label %in% md$id), length(tr$tip.label)==nrow(md))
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
# chytrid labels outside the outer ring; alternate the radial offset so adjacent tips stay readable
ct <- p0$data %>% filter(isTip, chy) %>% arrange(angle)
mk <- function(id, k){ force(id); force(k)
  geom_tiplab2(data=function(x) x[x$isTip & x$label==id,], aes(label=short), align=TRUE, size=3.4, colour="#D55E00",
               fontface="bold", linetype=NA, offset=ring_end+0.12+(k%%4)*0.5) }
for (i in seq_len(nrow(ct))) p1 <- p1 + mk(ct$label[i], i)
p1 <- p1 + theme(legend.position="right", legend.text=element_text(size=8), legend.title=element_text(size=9)) +
  labs(title="Gll domains (401), IQ-TREE ML, rooted on non-gellin ricin-B repeats",
       subtitle="Black dots: UFBoot >= 95. Inner ring: phylum. Outer ring: position G1-G10 (10-domain Mucorales proteins). Chytrid tips labelled d1-d7, dX.")
ggsave("tree8/gll8_ggtree_circular.png", p1, width=13, height=11, dpi=200, bg="white")
ggsave("tree8/gll8_ggtree_circular.pdf", p1, width=13, height=11, bg="white")
# ---- rectangular, every tip labelled
p2 <- ggtree(tr, size=0.25) %<+% d
p2 <- sup_pts(p2)
p2 <- p2 + geom_nodepoint(data=function(x) subset(x, !is.na(sup) & sup>=95), size=0.4, colour="black") +
  geom_tiplab(aes(label=lab, colour=Phylum, fontface=ifelse(chy,"bold","plain")), size=1.7, offset=0.07) +
  scale_colour_manual(values=pcol, name="Phylum") +
  geom_tippoint(aes(fill=Position), shape=21, size=1.4, stroke=0.15) +
  scale_fill_manual(values=poscol, name="Position", drop=FALSE) +
  geom_treescale(x=0, y=-4, width=0.5) + scale_x_continuous(expand=expansion(mult=c(0.01,0.5))) +
  theme(legend.position="top", legend.text=element_text(size=7)) +
  labs(title="Gll domains (401), IQ-TREE ML, rooted on non-gellin ricin-B repeats",
       subtitle="Black node dots: UFBoot >= 95. Label colour: phylum. Tip dot: position (G1-G10 for 10-domain Mucorales proteins).")
ggsave("tree8/gll8_ggtree_rect.png", p2, width=11, height=26, dpi=150, bg="white", limitsize=FALSE)
ggsave("tree8/gll8_ggtree_rect.pdf", p2, width=11, height=26, bg="white", limitsize=FALSE)
cat("done\n")
