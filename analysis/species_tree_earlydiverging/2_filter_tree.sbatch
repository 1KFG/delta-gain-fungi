#!/bin/bash -l
#SBATCH --job-name=sptree_tree
#SBATCH -p batch
#SBATCH -c 32
#SBATCH --mem=128g
#SBATCH --time=7-00:00:00
#SBATCH --output=/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/analysis/species_tree_earlydiverging/logs/tree_%j.log
set -eo pipefail
# phyling 2.3.1 has a bug: 'filter' and 'tree' subcommands never set func ("No module specified"). 2.3 works.
module load phyling/2.3
cd /bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/analysis/species_tree_earlydiverging
N=${TOPN:-100}
phyling filter -I /bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/analysis/species_tree_earlydiverging/align -n $N -o /bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/analysis/species_tree_earlydiverging/filter_top$N -t $SLURM_CPUS_PER_TASK
# quick FastTree concat tree first (minutes), then the IQ-TREE partitioned ML + UFBoot1000 + sCF
phyling tree -I /bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/analysis/species_tree_earlydiverging/filter_top$N -M ft -c -o /bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/analysis/species_tree_earlydiverging/tree_ft_top$N -t $SLURM_CPUS_PER_TASK
phyling tree -I /bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/analysis/species_tree_earlydiverging/filter_top$N -M iqtree -c -p -o /bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/analysis/species_tree_earlydiverging/tree_iqtree_top$N -t $SLURM_CPUS_PER_TASK --seed 20261218
