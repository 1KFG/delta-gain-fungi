One-off helpers of the joint-tree placement run for the ROS and metal topics (2026-11-27, PROVISIONAL).
Order (from analysis/pathway_census; the step 5 tools come from the melanin branch, copied unchanged except where noted):
  bin/pks_joint_candidates.py   candidate folders for one joint tree (rows per step, one row per protein, scores per step)
  slurm/extract_only.sbatch     domain extraction (step5_place.py extract) as its own job; prepare reuses it (PC_SKIP_EXTRACT=1)
  make_inputs.py                tree inputs: references, decoys, named leaves, outgroups (UniProt family fetch, alignability screen)
  submit_prepare.sh             step5_prepare_joint.sbatch (cluster, mafft, clipkit smart-gap, raxml-ng, clades)
  trim_and_tree.sh              re-trim with clipkit gappy + step5_tree_joint.sbatch (used when smart-gap keeps a gap-rich alignment)
  make_joint_pathway.py         pathway yaml with steps of several pathways, for assign_steps.py (PC_PATHWAY_YAML)
  slurm/step5_place_joint.sbatch  hmmalign, epa-ng (PC_EPA_ARGS='--filter-acc-lwr 0.999 --filter-max 10000'), assign, report
  fetch_picks.py, slurm/place_extra.sbatch   place the unverified ROS candidate tree leaves on a finished tree (not as leaves)
Changes to copied tools: slurm/step5_prepare_joint.sbatch reads PC_SKIP_EXTRACT; slurm/step5_tree_joint.sbatch passes PC_OUTGROUP_FA;
slurm/step5_place_joint.sbatch reads PC_PATHWAY_YAML. Defaults are unchanged.
These scripts are a record, not a general tool. Python: /usr/bin/python3.12.
Added during the run: stratified_reps.py (step-stratified representative draw, used for NOX), sampling_check.py (clusters and drawn
representatives per best step), mco_check.py and slurm/place_on_existing_tree.sbatch (Fet3 hits on the melanin mco_abr1 tree, read-only copy),
bs_stability.sh (raxml-ng --support and clade-rule stability over the bootstrap trees), submit_place.sh, trim_and_tree.sh.
Extra changes to copied tools: step5_prepare_joint.sbatch reads PC_SKIP_CLUSTER and PC_REP_IDS_FILE; step5_place_joint.sbatch runs hmmalign in parts
and allows proteins listed in extract_failures.tsv.
