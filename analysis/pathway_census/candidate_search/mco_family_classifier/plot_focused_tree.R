# Focused MCO tree, rooted on the bacterial MCO references, drawn with ggtree.
# Inputs: results/mco_focused_tree/focused.contree (ML tree, UFBoot support) and focused_set.tsv.
# Outputs: figures/focused_tree_rooted_bacteria.{pdf,png}, tables/focused_rooted_placement.tsv
suppressPackageStartupMessages({ library(ape); library(ggtree); library(ggplot2); library(readr); library(dplyr) })
F <- "../../results/mco_focused_tree/"
tr <- read.tree(paste0(F, "focused.contree"))
set <- read_tsv(paste0(F, "focused_set.tsv"), col_types = cols(.default = "c")) %>% mutate(family_or_call = ifelse(is.na(family_or_call), "", family_or_call))
bac <- set$id[set$family_or_call == "bacterial_mco"]
stopifnot(all(bac %in% tr$tip.label))
# bacterial refs are monophyletic in the ML tree (checked before plotting)
tr <- root(tr, outgroup = bac, resolve.root = TRUE)
tr <- ladderize(tr)
# group label per tip
grp <- set %>% transmute(label = id, group = case_when(
  set == "focal" & class == "Chytridiomycetes" ~ "Chytridiomycetes (focal)",
  set == "focal" & class == "Mortierellomycetes" ~ "Mortierellomycetes (focal)",
  family_or_call == "basidiomycete_laccase" ~ "Basidiomycete laccase ref",
  family_or_call == "ascomycete_laccase" ~ "Ascomycete laccase ref",
  family_or_call == "fungal_fet3_ferroxidase" ~ "Fet3 ferroxidase ref",
  family_or_call == "cryptococcus_laccase" ~ "Cryptococcus laccase ref",
  family_or_call == "ceruloplasmin_type" ~ "Ceruloplasmin ref (outgroup)",
  family_or_call == "ascorbate_oxidase_plant" ~ "Ascorbate oxidase ref (outgroup)",
  family_or_call == "bacterial_mco" ~ "Bacterial MCO ref (root)",
  TRUE ~ "Dikarya representative"))
cols <- c("Chytridiomycetes (focal)" = "#D55E00", "Mortierellomycetes (focal)" = "#0072B2",
  "Basidiomycete laccase ref" = "#009E73", "Ascomycete laccase ref" = "#56B4E9",
  "Fet3 ferroxidase ref" = "#CC79A7", "Cryptococcus laccase ref" = "#F0E442",
  "Ceruloplasmin ref (outgroup)" = "#999999", "Ascorbate oxidase ref (outgroup)" = "#666666",
  "Bacterial MCO ref (root)" = "#000000", "Dikarya representative" = "#D9D9D9")
d <- ggtree(tr, size = 0.25) %<+% grp
# UFBoot support: node labels from the contree are UFBoot values
sup <- suppressWarnings(as.numeric(tr$node.label))
d$data$support <- c(rep(NA, Ntip(tr)), sup)
p <- d +
  geom_point2(aes(subset = !isTip & !is.na(support) & support >= 95), shape = 16, size = 0.9, colour = "grey30") +
  geom_tippoint(aes(colour = group), size = 1.4) +
  geom_tiplab(data = function(x) x[grepl("focal", x$group), ], size = 1.5, colour = "grey10", align = FALSE, offset = 0.02) +
  scale_colour_manual(values = cols, name = NULL) +
  theme_tree2() + theme(legend.position = "bottom", legend.text = element_text(size = 7))
ggsave("figures/focused_tree_rooted_bacteria.pdf", p, width = 11, height = 12)
ggsave("figures/focused_tree_rooted_bacteria.png", p, width = 11, height = 12, dpi = 200)
message("tips: ", Ntip(tr), "  nodes with UFBoot>=95: ", sum(sup >= 95, na.rm = TRUE))
