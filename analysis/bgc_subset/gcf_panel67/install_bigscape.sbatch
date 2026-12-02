#!/usr/bin/bash -l
#SBATCH -p highclock -N 1 -n 1 -c 8 --mem 16gb --time 2:00:00
#SBATCH --out /bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi_wt_realdata/analysis/bgc_subset/gcf_panel67/logs/install_bigscape.%A.log
# Install BiG-SCAPE v2.0.3 (medema-group/BiG-SCAPE) as a conda env in the lab's shared condaenv folder.
set -euo pipefail
VER=v2.0.3
ENV=/bigdata/stajichlab/shared/condaenv/bigscape-2.0.3
W=$SCRATCH/bigscape_src; mkdir -p $W; cd $W
curl -fsSL -o environment.yml https://raw.githubusercontent.com/medema-group/BiG-SCAPE/$VER/environment.yml
/rhome/jstajich/.pixi/bin/micromamba create -y -p $ENV -f environment.yml
$ENV/bin/pip install --no-deps "git+https://github.com/medema-group/BiG-SCAPE.git@$VER"
$ENV/bin/bigscape --version
$ENV/bin/bigscape cluster --help | head -80
$ENV/bin/pip list 2>/dev/null | grep -i -E "bigscape|big-scape|pyhmmer"
