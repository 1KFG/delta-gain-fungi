#!/usr/bin/python3.12
"""Stage A: per-identity sharing tables (no tree). Run as a SLURM job.
Identities: U1a (multigene MIBiG best hit), U1b (one-protein MIBiG best hit),
U2a (core-protein family, 079 census), U2b (sorted set of U2a families per region).
Unit of observation = species name; names that are sp./cf./aff./uncultured/missing are one unit per genome.
Only non-edge regions. Ranks: NCBI taxonomy; empty rank = unknown (ignored in distinct counts)."""
import duckdb, sys, os, math
EXP = "/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/results/antismash_merged/20261127/export"
CEN = "/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/gcf_census_20261206"
OUT = os.path.join(os.path.dirname(os.path.abspath(sys.argv[0])), "results") if False else sys.argv[1]
os.makedirs(OUT, exist_ok=True)
c = duckdb.connect(); c.execute("set threads=%s; set memory_limit='12GB'" % os.environ.get("SLURM_CPUS_PER_TASK", "8"))
RANKS = ["genus", "family", "order", "class", "phylum"]
rd = lambda p: f"read_csv('{p}',delim='\t',header=true,all_varchar=true,quote='')"

c.execute(f"""create table gen as select genome, nullif(species,'') as species, nullif(genus,'') as genus, nullif("family",'') as "family",
 nullif("order",'') as "order", nullif("class",'') as "class", nullif(phylum,'') as phylum from {rd(EXP+'/genomes_v5.tsv.gz')} where run_status='ok'""")
c.execute("""create table unit_g as select genome, genus, "family", "order", "class", phylum,
 case when species is null or regexp_matches(species,'(^| )(sp\\.|cf\\.|aff\\.|uncultured|unidentified|bacterium)( |$)|^[A-Za-z]+ sp[0-9. ]') then 'G:'||genome else species end unit from gen""")
c.execute("""create table units as select unit, min(genus) as genus, min("family") as "family", min("order") as "order", min("class") as "class", min(phylum) as phylum from unit_g group by unit""")
n_units = c.sql("select count(*) from units").fetchone()[0]; n_gen = c.sql("select count(*) from gen").fetchone()[0]
print("genomes ok", n_gen, "units", n_units, file=sys.stderr)
# taxon sizes in units
for r in RANKS:
    c.execute(f'create table nu_{r} as select "{r}" t, count(*) n from units where "{r}" is not null group by 1')

reg = f"""select genome, record, region::int region, contig_edge, evidence_class, mibig_accession acc, similarity from {rd(EXP+'/regions_v5.tsv.gz')}"""
c.execute(f"create table reg as {reg}")
c.execute(f"""create table fam as select gcf_id, locustag genome, record, region::int region from {rd(CEN+'/gcf_regions.tsv.gz')}""")
c.execute("create table car as "
 "select 'U1a' typ, acc id, genome, record, region from reg where evidence_class='known_multigene' and contig_edge='false' union all "
 "select 'U1b', acc, genome, record, region from reg where evidence_class='known_single' and contig_edge='false' union all "
 "select 'U2a', gcf_id, genome, record, region from fam union all "
 "select 'U2b', sig, genome, record, region from (select genome, record, region, string_agg(gcf_id,'+' order by gcf_id) sig from fam group by 1,2,3)")
for t, n in c.sql("select typ, count(*) from car group by 1 order by 1").fetchall(): print(t, "carrier rows", n, file=sys.stderr)

# per identity x unit
c.execute("""create table iu as select car.typ, car.id, ug.unit, count(*) n_regions
 from car join unit_g ug using(genome) group by 1,2,3""")
c.execute("""create table iu_r as select iu.typ, iu.id, iu.unit, u.genus, u."family", u."order", u."class", u.phylum, iu.n_regions
 from iu join units u using(unit)""")
c.execute("""create table gcount as select typ,id,count(distinct genome) n_genomes, count(*) n_regions_all from car group by 1,2""")
for r in RANKS:
    c.execute(f"""create table m_{r} as select typ,id,t,k from (
       select typ,id,"{r}" t,count(*) k, row_number() over (partition by typ,id order by count(*) desc, "{r}") rn
       from iu_r where "{r}" is not null group by typ,id,"{r}") where rn=1""")
    c.execute(f"""create table kn_{r} as select typ,id,count(*) n_known from iu_r where "{r}" is not null group by 1,2""")
sel = ", ".join(f'count(distinct "{r}") n_{r}' for r in RANKS)
c.execute(f"create table st as select typ,id,count(*) n_units, {sel} from iu_r group by 1,2")
c.execute("create table st1 as select st.*, g.n_genomes, g.n_regions_all n_regions from st join gcount g using(typ,id)")
for r in RANKS:
    c.execute(f"""create table st1b as select s.*, m.t modal_{r}, m.k k_{r}, kn.n_known n_known_{r} from st1 s
       left join m_{r} m using(typ,id) left join kn_{r} kn using(typ,id)""")
    c.execute("drop table st1"); c.execute("alter table st1b rename to st1")
df = c.sql("select * from st1").df()
import numpy as np, pandas as pd
nu = {r: dict(c.sql(f"select t,n from nu_{r}").fetchall()) for r in RANKS}
df["lca_rank"] = np.select([df.n_units==1]+[df[f"n_{r}"]==1 for r in RANKS], ["single_unit"]+RANKS, "multi_phylum")
rob = np.full(len(df), "multi_phylum", dtype=object); done = np.zeros(len(df), bool)
for r in RANKS:
    ok = (df[f"k_{r}"]/df[f"n_known_{r}"] >= 0.9).fillna(False).to_numpy() & ~done
    rob[ok] = r; done |= ok
rob[(df.n_units==1).to_numpy()] = "single_unit"
df["robust_rank"] = rob
def wilson(k, n, z=1.96):
    p = k/n; d = 1+z*z/n; cc = p+z*z/(2*n); a = z*np.sqrt(p*(1-p)/n+z*z/(4*n*n)); return (cc-a)/d, (cc+a)/d
df["robust_taxon"] = None; df["k_robust"] = np.nan; df["N_robust"] = np.nan
for r in RANKS:
    m = df.robust_rank==r
    df.loc[m,"robust_taxon"] = df.loc[m,f"modal_{r}"]; df.loc[m,"k_robust"] = df.loc[m,f"k_{r}"]
    df.loc[m,"N_robust"] = df.loc[m,f"modal_{r}"].map(nu[r])
m = df.N_robust.notna() & (df.N_robust>0)
lo, hi = wilson(df.loc[m,"k_robust"].astype(float).to_numpy(), df.loc[m,"N_robust"].astype(float).to_numpy())
df["wilson_lo"] = np.nan; df["wilson_hi"] = np.nan; df.loc[m,"wilson_lo"] = lo; df.loc[m,"wilson_hi"] = hi
keep = ["typ","id","n_regions","n_genomes","n_units"]+[f"n_{r}" for r in RANKS]+["lca_rank","robust_rank","robust_taxon","k_robust","N_robust","wilson_lo","wilson_hi"]
for t, g in df[keep].groupby("typ"):
    g.drop(columns="typ").to_csv(f"{OUT}/identity_stats_{t}.tsv.gz", sep="\t", index=False)
    print(t, "identities", len(g), file=sys.stderr)
df[keep].to_parquet(f"{OUT}/identity_stats_all.parquet")
# housekeeping flag: carrier units >=50% of the units of >=2 phyla
c.execute("create table nph as select phylum t, count(*) n from units where phylum is not null group by 1")
c.execute("""create table hk as select typ,id,count(*) n_phyla_ge50 from (
  select iu_r.typ, iu_r.id, iu_r.phylum, count(*)*1.0/any_value(nph.n) f from iu_r join nph on nph.t=iu_r.phylum group by 1,2,3) where f>=0.5 group by 1,2""")
c.sql("select typ,id,n_phyla_ge50 from hk where n_phyla_ge50>=2").df().to_csv(f"{OUT}/housekeeping_flag.tsv.gz", sep="\t", index=False)
# U2a -> MIBiG map: per family, best-hit accessions of its non-edge regions
c.execute("""create table fm as select f.gcf_id, r.acc, r.evidence_class from fam f join reg r using(genome,record,region)""")
c.sql("""select gcf_id, count(*) n_regions, sum((acc is not null and acc<>'')::int) n_with_hit,
   count(distinct nullif(acc,'')) n_acc, mode(nullif(acc,'')) top_acc,
   sum((evidence_class='known_multigene')::int) n_multigene, sum((evidence_class='known_single')::int) n_single from fm group by 1""").df().to_csv(f"{OUT}/u2a_to_mibig.tsv.gz", sep="\t", index=False)
c.sql("""select gcf_id, acc, count(*) n_regions from fm where acc is not null and acc<>'' group by 1,2""").df().to_csv(f"{OUT}/u2a_mibig_pairs.tsv.gz", sep="\t", index=False)
# denominators
c.sql("select 'genomes_ok' k, count(*) v from gen union all select 'units', count(*) from units union all select 'regions_total', count(*) from reg union all select 'regions_nonedge', count(*) from reg where contig_edge='false'").df().to_csv(f"{OUT}/denominators.tsv", sep="\t", index=False)
c.sql("select typ, count(*) n_car_rows from car group by 1").df().to_csv(f"{OUT}/carrier_rows.tsv", sep="\t", index=False)
c.execute(f"copy (select * from units) to '{OUT}/units.tsv.gz' (delimiter '\t', header)")
c.execute(f"copy (select * from unit_g) to '{OUT}/unit_genome.tsv.gz' (delimiter '\t', header)")
print("done", file=sys.stderr)
