#!/bin/bash
# Re-trim the joint alignment with clipkit gappy (columns with more than PC_GAP gap fraction removed) and run the tree + clades stage
# (slurm/step5_tree_joint.sbatch). Usage (from analysis/pathway_census): trim_and_tree.sh <tree_id> <joint_id> "<STEP=ref.faa ...>" "<STEP=decoy.faa ...>" <threads> [local]
# Why: the smart-gap trim of the SOD joint alignment kept 90.6% gaps in 2,131 columns (919 taxa). See the note.
T=$1; J=$2; REFSTEPS=$3; STEPDEC=$4; CPUS=${5:-4}; MODE=${6:-}
R=$PWD/results/step5/ros_metal; I=$R/inputs_$T; O=$R/$J
set +eu; module load clipkit/1.3.0; set -eu
command -v clipkit >/dev/null || export PATH=/opt/linux/rocky/8.x/x86_64/pkgs/clipkit/1.3.0/bin:$PATH
clipkit $O/ref_set.aln.faa -m gappy -g ${PC_GAP:-0.9} -o $O/ref_set.trim.afa > $O/clipkit.log 2>&1
awk '/^>/{n++; next} n==1{L+=length($0)}END{print "trimmed columns", L}' $O/ref_set.trim.afa
export PC_ROOT=$PWD PC_STEP=$J PC_OUT=$O PC_REFS_STEPS="$REFSTEPS" PC_DECOYS_FA=$I/decoys_all.faa PC_STEP_DECOYS="$STEPDEC" \
  PC_MEMBERS_FA=$I/named_members.faa PC_RAXML_STARTS='pars{2}' PC_RAXML_WORKERS=${PC_RAXML_WORKERS:-1}
[ -n "${NOOG:-}" ] || export PC_OUTGROUP_FA=$I/outgroups.faa
if [ "$MODE" = local ]; then
  SLURM_CPUS_PER_TASK=$CPUS nohup bash $PWD/slurm/step5_tree_joint.sbatch > $O/local_tree.out 2>&1 &
  echo "local pid $!"
else
  sbatch --parsable --export=ALL -p intel -c $CPUS --mem=${PC_MEM:-8G} -D $O $PWD/slurm/step5_tree_joint.sbatch
fi
