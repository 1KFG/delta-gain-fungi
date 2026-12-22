#!/usr/bin/env Rscript
# ggtree figures of the 111-domain trimmed trees: fm_small/fm.contree (FoldMason) and fm_small/hm.contree (hmmalign).
# Run from analysis/gellin_structure. Writes figures/out/fig12_fm_small_foldmason.{png,pdf} and fig13_fm_small_hmmalign.{png,pdf}.
suppressPackageStartupMessages({library(ape);library(phangorn);library(ggtree);library(ggplot2);library(dplyr);library(viridisLite)})
md <- read.delim("tree9/domains.tsv", stringsAsFactors=FALSE)
map <- read.delim("fm401/id_map.tsv", stringsAsFactors=FALSE)
md$safe <- map$safe_id[match(md$id, map$original_id)]
short_sp <- function(x) { w <- strsplit(sub(" \\(.*","",x)," ")[[1]]; if (length(w)>1) paste0(substr(w[1],1,1),". ",w[2]) else w[1] }
info_old <- md %>% transmute(tip=safe, group=ifelse(phylum=="Chytridiomycota","Cr3580",ifelse(phylum=="Mucoromycota","Mucoromycota",ifelse(phylum=="Mortierellomycota","Mortierellomycota","Outgroup"))),
  pos=ifelse(phylum=="Mucoromycota" & n_in_protein==10, paste0("G",idx), NA),
  lab=ifelse(phylum=="Chytridiomycota", paste0("C. replicatum 013580 d", ifelse(idx==0,"X",idx)),
        ifelse(phylum=="outgroup", ifelse(grepl("6LCI",id),"6LCI mdaA-1 (PDB)",paste0("outgroup ", sub(".*\\|","",id))), paste0(sapply(species, short_sp)," ", sub("-T1","",sub(".*_","",protein))," ", ifelse(phylum=="Mucoromycota", paste0("G",idx), paste0("d",idx,"/",n_in_protein))))))
newp <- c(Cladochytrium_replicatum_002675="Cr2675", Cladochytrium_replicatum_011026="Cr1026", Nowakowskiella_JEL0078_006403="Nw0078", Nowakowskiella_JEL0407_008053="Nw0407")
newl <- c(Cladochytrium_replicatum_002675="C. replicatum 002675", Cladochytrium_replicatum_011026="C. replicatum 011026", Nowakowskiella_JEL0078_006403="Nowakowskiella JEL0078 006403", Nowakowskiella_JEL0407_008053="Nowakowskiella JEL0407 008053")
fa <- readLines("fm_small/domains_all.fa"); ids <- sub("^>","",fa[startsWith(fa,">")])
new_ids <- ids[!ids %in% info_old$tip]
info_new <- data.frame(tip=new_ids, group=newp[sub("__.*","",new_ids)], pos=NA,
  lab=paste0(newl[sub("__.*","",new_ids)], " d", sub("of.*","",sub(".*__d","",new_ids)), "/", sub(".*of","",new_ids)), stringsAsFactors=FALSE)
info <- bind_rows(info_old, info_new); rownames(info) <- info$tip
stopifnot(all(ids %in% info$tip), !any(duplicated(info$lab[info$tip %in% ids])))
gcol <- c(Cr3580="#D55E00", Cr2675="#CC79A7", Cr1026="#E69F00", Nw0078="#882255", Nw0407="#117733", Mucoromycota="#555555", Mortierellomycota="#009E73", Outgroup="#0072B2")
gnames <- c(Cr3580="C. replicatum 013580", Cr2675="C. replicatum 002675", Cr1026="C. replicatum 011026", Nw0078="Nowakowskiella JEL0078", Nw0407="Nowakowskiella JEL0407", Mucoromycota="Mucoromycota", Mortierellomycota="Mortierellomycota", Outgroup="outgroup")
poscol <- setNames(viridis(10, option="D", end=0.95), paste0("G",1:10))
draw <- function(treefile, title, sub, out){
  tr <- read.tree(treefile); stopifnot(setequal(tr$tip.label, ids))
  tr$node.label <- suppressWarnings(as.numeric(tr$node.label))
  tr <- ladderize(phangorn::midpoint(tr, node.labels="support"))   # outgroup repeats are not a clade in these trees: midpoint root, for display only
  d <- info[tr$tip.label,]; d$Group <- factor(d$group, levels=names(gcol)); d$Position <- factor(d$pos, levels=names(poscol))
  chy <- d$group %in% c("Cr3580","Cr2675","Cr1026","Nw0078","Nw0407"); d$chy <- chy; d <- cbind(tipid=rownames(d), d[,setdiff(names(d),"tip")], stringsAsFactors=FALSE)
  p <- ggtree(tr, size=0.3) %<+% d
  p$data$sup <- ifelse(!p$data$isTip, suppressWarnings(as.numeric(p$data$label)), NA)
  p <- p + geom_nodepoint(data=function(x) subset(x, !is.na(sup) & sup>=95), size=0.9, colour="black") +
    geom_tiplab(aes(label=lab, colour=Group, fontface=ifelse(chy,"bold","plain")), size=2.6, offset=0.02) +
    scale_colour_manual(values=gcol, labels=gnames, name="Source of the domain") +
    geom_tippoint(aes(fill=Position), shape=21, size=1.8, stroke=0.2, colour="grey30") +
    scale_fill_manual(values=poscol, na.value="white", name="Position\n(Mucorales 10-domain)", drop=FALSE, na.translate=FALSE) +
    guides(colour=guide_legend(override.aes=list(label="\u25A0", size=4, fontface="plain"))) +
    geom_treescale(x=0, y=-2, width=0.5) + scale_x_continuous(expand=expansion(mult=c(0.01,0.6))) +
    theme(legend.position="right", legend.text=element_text(size=8)) + labs(title=title, subtitle=sub)
  ggsave(paste0(out,".png"), p, width=11, height=17, dpi=150, bg="white", limitsize=FALSE); ggsave(paste0(out,".pdf"), p, width=11, height=17, bg="white", limitsize=FALSE)
}
draw("fm_small/fm.contree", "Figure 12. 111 Gll domains, FoldMason structure alignment (139 columns), Q.yeast+R7", "Midpoint root, for display only (the 9 non-gellin outgroup repeats are not a clade). Black dots: UFBoot >= 95.\nChytrid labels are bold and coloured by protein. Tip fill: Mucor position G1-G10.", "figures/out/fig12_fm_small_foldmason")
draw("fm_small/hm.contree", "Figure 13. 111 Gll domains, hmmalign alignment (140 columns), Q.yeast+R7", "Same domains, rooting and colours as Figure 12. Black dots: UFBoot >= 95.", "figures/out/fig13_fm_small_hmmalign")
cat("done\n")
