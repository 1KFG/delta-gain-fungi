#!/bin/bash
# Build the per-module calls tables and the pruned tree for the DNA repair gain/loss runs (PROVISIONAL).
# Only `target` steps of step_labels.b100.PROVISIONAL.tsv are used. No BASH_SOURCE: PC_ROOT is passed in.
# Required env: PC_ROOT (analysis/pathway_census). Output: $PC_ROOT/results/gainloss/dna_repair/<module>/{steps.config.tsv,calls.tsv,...}
set -euo pipefail
cd "${PC_ROOT:?}"
B=/bigdata/stajichlab/shared/projects/BFD
REPS=$B/BFD_dashboard/atlas_data/phylo/genus_representatives.tsv
TAX=$B/Fungi_BFD_runs/tables/species.parquet
TREE=$B/BFD_dashboard/atlas_data/phylo/results/protein/buildtree/fungi_odb10/fasttree/protein-atlas_genus_reps-taxa_1654.fungi_odb10.fasttree.support.treefile
SD=results/search/dna_repair_full
G=results/gainloss/dna_repair
export PYTHONDONTWRITEBYTECODE=1
module unload R 2>/dev/null || true
module load R/4.2.0
/usr/bin/python3.12 curation_scripts/dna_repair_gainloss/dr_gl_config.py --root "$PWD" --out-dir "$G"
for M in $(cut -f2 "$G/step_module_target.tsv" | tail -n +2 | sort -u); do
  /usr/bin/python3.12 bin/make_calls_table.py --reps "$REPS" --taxonomy "$TAX" --search-dir "$SD" --config "$G/$M/steps.config.tsv" \
    --root "$PWD" --prefix-aliases results/manifests/prefix_aliases.6rows.tsv --out "$G/$M/calls_pre_drop.tsv" 2> "$G/$M/make_calls.log"
  cp "$G/$M/calls_pre_drop.tsv" "$G/$M/calls_all_steps.tsv"
  cp "$G/$M/calls.summary.tsv" "$G/$M/calls_all_steps.summary.tsv"
  /usr/bin/python3.12 bin/drop_phylum_calls.py --calls "$G/$M/calls_pre_drop.tsv" --phylum Microsporidia --out "$G/$M/calls.tsv" --dropped-list "$G/$M/dropped_tips.txt"
done
M1=$(cut -f2 "$G/step_module_target.tsv" | tail -n +2 | sort -u | head -1)
Rscript bin/prune_tree_tips.R "$TREE" "$G/$M1/dropped_tips.txt" "$G/tree.noMicrosporidia.nwk"
for M in $(cut -f2 "$G/step_module_target.tsv" | tail -n +2 | sort -u); do /usr/bin/python3.12 curation_scripts/dna_repair_gainloss/dr_gl_filter_steps.py --calls "$G/$M/calls.tsv"; done
