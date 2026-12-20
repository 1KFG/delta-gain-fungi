#!/usr/bin/env Rscript
# For each chytrid Gll domain in the 678-domain tree: nearest non-chytrid domain, and the smallest clade that joins it to a non-chytrid leaf, with UFBoot.
# Run from analysis/gellin_structure/all_ZZF. Writes domain_alignment/tree/chytrid_placement.tsv. Midpoint root only for orientation; clade supports do not depend on it.
suppressMessages({library(ape);library(phangorn)})
tr<-read.tree("domain_alignment/tree/gll_domains.treefile"); tr$node.label<-suppressWarnings(as.numeric(sub(".*/","",tr$node.label)))
idx<-read.delim("domain_alignment/tree/domain_index.tsv",stringsAsFactors=F)
dp<-read.delim("domain_alignment/diphe_scores.tsv",stringsAsFactors=F); dp$tip<-paste0(dp$taxon,"_at_",dp$from,"-",dp$to)
md<-merge(idx,dp[,c("tip","subphylum")],by="tip"); rownames(md)<-md$tip
tr<-midpoint(tr,node.labels="support"); n<-Ntip(tr); D<-cophenetic(tr)
ch<-tr$tip.label[md[tr$tip.label,"subphylum"]=="Chytridiomycotina"]; others<-setdiff(tr$tip.label,ch)
res<-NULL
for(t in ch){
  nn<-others[which.min(D[t,others])]
  for(a in Ancestors(tr,match(t,tr$tip.label),"all")){tips<-tr$tip.label[Descendants(tr,a,"tips")[[1]]]; if(any(!tips%in%ch)) break}
  nums<-table(md[tips[!tips%in%ch],"domain_n"])
  res<-rbind(res,data.frame(tip=t,domain_n=md[t,"domain_n"],nearest_nonchytrid_domain_n=md[nn,"domain_n"],join_clade_size=length(tips),join_clade_nonchytrid=sum(!tips%in%ch),join_clade_commonest_domain_n=names(nums)[which.max(nums)],join_ufboot=tr$node.label[a-n]))
}
write.table(res,"domain_alignment/tree/chytrid_placement.tsv",sep="\t",quote=F,row.names=F)
cat("same domain number as nearest non-chytrid:",sum(res$domain_n==res$nearest_nonchytrid_domain_n),"of",nrow(res),"\n")
cat("join at UFBoot>=95:",sum(res$join_ufboot>=95),"of",nrow(res),"\n")
