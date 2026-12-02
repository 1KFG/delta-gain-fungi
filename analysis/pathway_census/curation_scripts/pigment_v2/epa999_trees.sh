#!/bin/bash
# Lists the earlier trees for the epa-ng re-placement (2026-11-28): name<TAB>pathway<TAB>src folder. Excludes: folders without a jplace (no placement run), _par/_epafilter/_allplace copies,
# and the 7 pigment trees (done in results/step5/pigment_replace as *_ctrl).
B=/bigdata/stajichlab/shared/projects/BFD
for pw in carotenoid; do for d in $B/DeltaGain_Fungi_wt_realdata/analysis/pathway_census/results/step5/$pw/*/; do echo "$pw $d"; done; done
for pw in melanin_dhn melanin_ldopa mycosporine; do for d in $B/DeltaGain_Fungi_wt_step5b/analysis/pathway_census/results/step5/$pw/*/; do echo "$pw $d"; done; done
