# Machine-learning papers relevant to fungal terpene diversity in BFD

Status: 2026-12-01. Source: one search per topic, read from search snippets. Full texts were not read. Treat each line as REPORTED until someone reads the paper.

## Papers and what each would give us

| Paper | What it does | What we could use | Fit to BFD | Source |
|---|---|---|---|---|
| CLEAN (Yu et al., Science 2023, doi 10.1126/science.adf2465) | Contrastive learning on protein sequence embeddings to predict EC numbers; beats BLASTp on its test set; pretrained weights; web server | Annotate TPS and prenyl synthases with EC numbers; flag EC-label disagreement with the motif call | Good for the family-level question. It does not see fungal product class, and EC is coarser than product | [Illinois record](https://experts.illinois.edu/en/publications/enzyme-function-prediction-using-contrastive-learning/), [code](https://github.com/tttianhao/CLEAN) |
| TpsGPT (arXiv 2512.08772, NeurIPS 2025 workshop) | Fine-tunes ProtGPT2 on about 79k UniProt terpene synthases; generates candidates; some confirmed active in the lab | A generator for candidate TPS sequences. Use only as a test bed, not as evidence. Training size differs between arXiv v1 and v2 | Low for discovery in BFD. It shows that a protein language model can learn TPS sequence rules | [arXiv v2](https://arxiv.org/html/2512.08772v2), [NeurIPS](https://neurips.cc/virtual/2025/125901) |
| bioRxiv 10.1101/2024.01.29.577750 (EnzymeExplorer-style pipeline) | Structure-aware alignment plus a protein language model to predict TPS activity and substrate | Its benchmark for TPS substrate prediction; a template for a structure-plus-language-model check | Medium. A preprint, so check its peer-review status before citing | [bioRxiv](https://www.biorxiv.org/content/10.1101/2024.01.29.577750.full.pdf) |
| DeepBGC (Hannigan et al., 2019) | Recurrent network on Pfam domain vectors to find and classify BGCs in bacterial genomes | An alternative cluster detector for the region-grammar question (Model B). Not a replacement for antiSMASH | Low to medium. Trained on bacteria; fungal performance not checked here | [PubMed 31400112](https://pubmed.ncbi.nlm.nih.gov/31400112/), [PMC6765103](https://pmc.ncbi.nlm.nih.gov/articles/PMC6765103) |
| BiGCARP (self-supervised; trained on antiSMASH labels) | Predicts product class of a cluster from its protein content | A baseline for cluster-level product class; its labels come from antiSMASH, so it inherits antiSMASH's rule set | Medium. Labels are circular for our antiSMASH-based questions | [PMC10241353](https://pmc.ncbi.nlm.nih.gov/articles/PMC10241353) |
| BGC-MAC and BGC-MAP (2026, attention models) | Classifies BGCs by natural product class; the authors report better results than antiSMASH and DeepBGC | Candidate product-class model. Check whether the authors' benchmark is independent of antiSMASH labels | Medium. Result is from the authors' own paper | [PubMed 41412814](https://pubmed.ncbi.nlm.nih.gov/41412814/), [PMC12744964](https://pmc.ncbi.nlm.nih.gov/articles/PMC12744964) |
| Foldseek (van Kempen et al., Nature Biotechnology 2024, doi 10.1038/s41587-023-01773-0) | Structure search by converting structures to a 3Di alphabet; searches the AlphaFold database quickly; sensitivity near Dali and TM-align | The structure-match step for Q3: each TPS model against PDB and AlphaFold DB | High. Needed for the structure-coverage stage. Check whether it is installed on HPCC | [Springer](https://link.springer.com/10.1038/s41587-023-01773-0), [PMC](https://pmc.ncbi.nlm.nih.gov/articles/pmid/37156916) |

## What this means for the plan

1. The family-count baseline (Stage 5, Step 1) needs none of these models. It uses Pfam counts from BFD `pfam.parquet` and antiSMASH subtype labels from the v5 export.
2. For a pretrained embedding (Model A), CLEAN and similar tools are the model class to start from. Use their weights. Do not train a base model on about 262k regions.
3. Model B (a cluster-level transformer) has the weakest case. Most published cluster models are trained on antiSMASH or MIBiG labels, which we would be learning back. Use it only after the baseline and Model A are scored on a held-out species set.
4. Foldseek is the most immediately useful tool for Q3. It needs a PDB and AlphaFold DB copy, which is not verified here.

## Gaps I did not check

- Whether any of these models was trained on fungal terpene data, or evaluated on Ascomycota and Basidiomycota.
- Peer-review status of the TpsGPT and bioRxiv papers.
- Whether BGC-MAC's benchmark uses labels independent of antiSMASH.
- Whether CLEAN or Foldseek are installed on HPCC, and their GPU needs.
