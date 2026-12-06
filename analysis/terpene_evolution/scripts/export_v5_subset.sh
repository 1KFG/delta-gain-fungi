#!/usr/bin/env bash
# Export v5 regions and region genes for the genomes in a manifest (first column = genome ID).
# Usage: module load duckdb; bash scripts/export_v5_subset.sh MANIFEST OUTDIR
# Writes OUTDIR/v5_regions.tsv and OUTDIR/v5_genes.tsv (DuckDB, tab-separated, header).
# Column "end" is quoted in the SQL because it is a reserved word in DuckDB.
set -euo pipefail
MANIFEST=${1:?manifest}; OUT=${2:?outdir}
E=/bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi/EBC_share/antismash_v5_20261127
mkdir -p "$OUT"
# genome ID = column 2 when the manifest has a 'bundle' header (cug_full/manifest.tsv), else column 1
G=$(awk -F'\t' 'NR==1 && $1=="bundle" {c=2; next} NR==1 {c=1} {id=$c} id ~ /^F[0-9A-F]{6,8}$/ {printf "%s'\''%s'\''", (n++?",":""), id}' "$MANIFEST")
[ -n "$G" ] || { echo "no genome IDs in $MANIFEST" >&2; exit 1; }
duckdb -c "
COPY (SELECT split_part(locustag,'_',1) AS genome, record, region, start, \"end\", products, n_cds, contig_edge, core_start, core_end
      FROM read_parquet('$E/bgc_cluster.parquet') WHERE split_part(locustag,'_',1) IN ($G))
  TO '$OUT/v5_regions.tsv' (DELIMITER '\t', HEADER);
COPY (SELECT split_part(locustag,'_',1) AS genome, locustag, record, region, gene_id, start, \"end\", gene_kind, functions
      FROM read_parquet('$E/bgc_cluster_gene.parquet') WHERE split_part(locustag,'_',1) IN ($G))
  TO '$OUT/v5_genes.tsv' (DELIMITER '\t', HEADER);"
wc -l "$OUT/v5_regions.tsv" "$OUT/v5_genes.tsv"
