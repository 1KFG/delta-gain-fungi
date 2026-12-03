#!/usr/bin/bash -l
#SBATCH -p intel -c 4 -N 1 -n 1 --mem 24gb --time 02:00:00 -J lac_pfam_survey
#SBATCH --out candidate_search/laccase/logs/pfam_survey.%A.log
# Run from analysis/pathway_census. Read-only on the BFD tables.
set -euo pipefail
/usr/bin/python3.12 candidate_search/laccase/bfd_pfam_survey.py candidate_search/laccase/tables
