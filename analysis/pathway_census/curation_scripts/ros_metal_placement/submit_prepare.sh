#!/bin/bash
# Submit step5_prepare_joint.sbatch for one joint tree. Usage (from analysis/pathway_census):
#   submit_prepare.sh <tree_id> <joint_id> <identity> <max_reps> "<STEP=ref.faa ...>" "<STEP=decoy.faa ...>" <cpus> [dependency]
# Inputs are read from results/step5/ros_metal/inputs_<tree_id>; the run folder is results/step5/ros_metal/<joint_id>.
# The extraction output (domains.faa) is reused when present (PC_SKIP_EXTRACT=1).
T=$1; J=$2; ID=$3; MAXR=$4; REFSTEPS=$5; STEPDEC=$6; CPUS=${7:-8}; DEP=${8:-}
PWD_ROOT_SBATCH=$PWD/slurm/step5_prepare_joint.sbatch
R=$PWD/results/step5/ros_metal; I=$R/inputs_$T; O=$R/${OUTNAME:-$J}
export PC_ROOT=$PWD PC_PATHWAY=${PC_PATHWAY:-antioxidant_ros} PC_STEP=$J PC_CAND_DIR=$PWD/results/search/${J}_union PC_OUT=$O \
  PC_REFS_ALL=$I/refs_all.faa PC_REFS_STEPS="$REFSTEPS" PC_DECOYS_FA=$I/decoys_all.faa PC_STEP_DECOYS="$STEPDEC" \
  PC_MEMBERS_FA=$I/named_members.faa \
  PC_RAXML_THREADS=$CPUS PC_RAXML_STARTS='pars{2}' PC_MIN_SEQ_ID=$ID PC_MAX_REPS=$MAXR \
  PC_GENOMES=$PWD/results/manifests/genomes.corrected.tsv.zst PC_SKIP_EXTRACT=1
[ -n "${NOOG:-}" ] || export PC_OUTGROUP_FA=$I/outgroups.faa PC_OUTGROUP_ROLE=tree_outgroup   # NOOG=1: no outgroups (owner decision 2026-11-27)
if [ "${LOCAL:-0}" = 1 ]; then  # run inside the current allocation (used while the account memory limit blocked new jobs)
  cd $O && SLURM_CPUS_PER_TASK=$CPUS nohup bash $PWD_ROOT_SBATCH > $O/local_prepare.out 2>&1 &
  echo "local pid $!"; exit 0
fi
sbatch --parsable --export=ALL -p intel -c $CPUS --mem=${PC_MEM:-32G} -t ${PC_TIME:-12:00:00} ${DEP:+--dependency=afterok:$DEP} -D $O $PWD/slurm/step5_prepare_joint.sbatch
