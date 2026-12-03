#!/usr/bin/env python3
"""Survey of multicopper-oxidase (laccase-type) domains in BFD: proteins with all three Cu-oxidase Pfam domains
(PF00394 Cu-oxidase, PF07731 Cu-oxidase_2, PF07732 Cu-oxidase_3), per genome, class and genus.
Reads BFD pfam.parquet and species.parquet (read only). Usage: bfd_pfam_survey.py OUTDIR
A protein with the three domains is a multicopper-oxidase-like protein. It is NOT a laccase call: Fet3, ascorbate oxidase,
bilirubin oxidase and ferroxidases also have these domains. Hit filter: domain i-evalue <= 1e-5 for each domain."""
import sys, pathlib, duckdb
out = pathlib.Path(sys.argv[1]); out.mkdir(parents=True, exist_ok=True)
T = "/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/tables/"
c = duckdb.connect()
c.execute("PRAGMA threads=4")
c.execute(f"""CREATE TEMP TABLE cu AS
  SELECT protein_id, split_part(protein_id,'_',1) AS locustag,
         max((pfam_acc LIKE 'PF00394%')::int) AS d1, max((pfam_acc LIKE 'PF07731%')::int) AS d2, max((pfam_acc LIKE 'PF07732%')::int) AS d3,
         max(env_to-env_from) AS span
  FROM read_parquet('{T}pfam.parquet')
  WHERE (pfam_acc LIKE 'PF00394%' OR pfam_acc LIKE 'PF07731%' OR pfam_acc LIKE 'PF07732%') AND domain_i_evalue <= 1e-5
  GROUP BY protein_id""")
c.execute("CREATE TEMP TABLE mco AS SELECT * FROM cu WHERE d1=1 AND d2=1 AND d3=1")
print("proteins with at least one Cu-oxidase domain:", c.execute("select count(*) from cu").fetchone()[0])
print("proteins with all three:", c.execute("select count(*) from mco").fetchone()[0])
c.execute(f"CREATE TEMP TABLE sp AS SELECT LOCUSTAG, PHYLUM, SUBPHYLUM, CLASS, \"ORDER\" AS ord, FAMILY, GENUS, SPECIES FROM read_parquet('{T}species.parquet')")
c.execute("""CREATE TEMP TABLE per_genome AS SELECT m.locustag, count(*) n_mco FROM mco m GROUP BY m.locustag""")
q = """SELECT s.PHYLUM, s.SUBPHYLUM, s.CLASS, s.ord AS "ORDER", count(DISTINCT s.LOCUSTAG) n_genomes,
         count(DISTINCT g.locustag) genomes_with_mco, sum(g.n_mco) mco_proteins,
         round(avg(g.n_mco),2) mean_per_genome_with
       FROM sp s LEFT JOIN per_genome g ON g.locustag = s.LOCUSTAG
       GROUP BY ALL ORDER BY n_genomes DESC"""
c.execute(f"COPY ({q}) TO '{out}/mco_by_order.tsv' (DELIMITER '\t', HEADER)")
q2 = """SELECT s.PHYLUM, s.CLASS, s.GENUS, count(DISTINCT s.LOCUSTAG) n_genomes, count(DISTINCT g.locustag) genomes_with_mco,
          sum(g.n_mco) mco_proteins
        FROM sp s LEFT JOIN per_genome g ON g.locustag = s.LOCUSTAG
        WHERE s.CLASS IN ('Agaricomycetes','Tremellomycetes') GROUP BY ALL ORDER BY mco_proteins DESC NULLS LAST"""
c.execute(f"COPY ({q2}) TO '{out}/mco_agarico_tremello_by_genus.tsv' (DELIMITER '\t', HEADER)")
c.execute(f"COPY (SELECT m.protein_id, m.locustag, m.span FROM mco m) TO '{out}/mco_proteins.tsv.gz' (DELIMITER '\t', HEADER, COMPRESSION gzip)")
print("done")
