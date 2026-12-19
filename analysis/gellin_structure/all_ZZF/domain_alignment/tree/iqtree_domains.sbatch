#!/bin/bash
#SBATCH -p stajichlab -A stajichlab -c 16 --mem=24g --time=2-00:00:00 -J gll_dom_iqtree
#SBATCH --out=/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/analysis/gellin_structure/all_ZZF/domain_alignment/logs/iqtree_domains_%j.log
module load iqtree/3.0.1
cd /bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/analysis/gellin_structure/all_ZZF/domain_alignment/tree
iqtree3 -s gll_domains_87.match.iq.afa -m MFP -B 1000 --alrt 1000 -T $SLURM_CPUS_PER_TASK --prefix gll_domains --seed 12345
