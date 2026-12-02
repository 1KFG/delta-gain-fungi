#!/bin/bash
# Submit stages for one DNA repair joint tree (run from analysis/pathway_census). No BASH_SOURCE: paths from $PWD.
# Usage: dr_submit.sh place <tree> [cpus] [mem] [dependency job id] | boot <tree> <replicates per task> <tasks> [dependency job id] | stab <tree> [dependency]
S=$1; T=$2
R=$PWD/results/step5/${DR_RESDIR:-dna_repair}; O=$R/$T; I=$R/inputs_$T
STEPS=$(awk -F'\t' -v t=$T '$1==t{gsub(",", " ", $2); print $2}' ${DR_TREES:-$PWD/curation_scripts/dna_repair_placement/trees.tsv})
mkdir -p $PWD/logs_dr
case $S in
place)
  CPUS=${3:-8}; MEM=${4:-24G}; DEP=${5:-}
  export PC_ROOT=$PWD PC_STEP=$T PC_PATHWAY=$T PC_PATHWAY_YAML=$I/pathway.yaml PC_CAND_DIR=$PWD/results/search/dr_${T}_union \
    PC_STEP_CAND_DIR=$PWD/results/search/dr_$T PC_STEPS="$STEPS" PC_MIN_SUPPORT=0.5 PC_SCORES=$PWD/results/search/dr_$T/pks_scores.tsv \
    PC_GENOMES=$PWD/results/manifests/genomes.tsv.zst PC_OUT=$O PC_EPA_ARGS='--filter-acc-lwr 0.999 --filter-max 10000'
  sbatch --parsable --export=ALL -p intel -c $CPUS --mem=$MEM -J dr_place_$T ${DEP:+--dependency=afterok:$DEP} -D $PWD/logs_dr $PWD/slurm/step5_place_joint.sbatch ;;
boot)
  PER=$3; N=$4; DEP=${5:-}
  export PC_OUT=$O PC_BS_PER_TASK=$PER PC_BS_EXTRA='--opt-topology nni' PC_BS_DIR=bootstrap_nni
  sbatch --parsable --export=ALL -p intel -c 1 --mem=4G --array=1-$N -J dr_boot_$T ${DEP:+--dependency=afterok:$DEP} -D $PWD/logs_dr $PWD/slurm/step5_bootstrap_joint.sbatch ;;
stab)
  DEP=${3:-}
  cat > $O/stab_run.sh <<EOS
#!/bin/bash
set -e
cd $PWD
export PC_OUT=$O PC_BS_DIR=bootstrap_nni SLURM_CPUS_PER_TASK=2
bash $PWD/slurm/step5_support_joint.sbatch | tail -1
REFARGS=""; for f in $I/refs_*.faa; do b=\$(basename \$f .faa); [ "\$b" = refs_all ] && continue; REFARGS="\$REFARGS \${b#refs_}=\$f"; done
/usr/bin/python3.12 bin/step5_bootstrap.py stability --best-tree $O/ref.raxml.bestTree --refs \$REFARGS --decoys $I/decoys_all.faa \
  --decoy-scope union --out-tsv $O/bootstrap_nni/stability.tsv --out-json $O/bootstrap_nni/stability.json --bs-trees $O/bootstrap_nni/all.bootstraps | tail -1
/usr/bin/python3.12 bin/step5_bootstrap.py support --best-tree $O/ref.raxml.bestTree --refs \$REFARGS --decoys $I/decoys_all.faa --decoy-scope union \
  --fbp-tree $O/support_bootstrap_nni.raxml.supportFBP --tbe-tree $O/support_bootstrap_nni.raxml.supportTBE --out-tsv $O/bootstrap_nni/support_nodes.tsv --out-json $O/bootstrap_nni/support_nodes.json | tail -1
cat $O/bootstrap_nni/stability.tsv
EOS
  sbatch --parsable --export=ALL -p intel -c 2 --mem=8G -J dr_stab_$T ${DEP:+--dependency=afterok:$DEP} -D $PWD/logs_dr $O/stab_run.sh ;;
esac
