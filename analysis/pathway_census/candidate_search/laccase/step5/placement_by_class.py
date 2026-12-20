#!/usr/bin/env python3.12
"""Placement calls of laccase_agaricomycotina by class (writes candidate_search/laccase/tables/step5_placement_by_class.tsv). Run from analysis/pathway_census.
Genomes: BFD species.parquet. genomes_searched = genomes of the manifest in the class; genomes_with_candidates = genomes with at least one search hit. Calls from placements_detail.tsv (clade_call: target, decoy = other side, unassigned, outgroup)."""
import io, subprocess, duckdb, pandas as pd
D = "results/step5/melanin_laccase/laccase_agaricomycotina/placements_detail.tsv"
SP = "/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/tables/species.parquet"
p = pd.read_csv(D, sep="\t", usecols=["protein_id", "clade_call"]); p["locustag"] = p.protein_id.str.split("_").str[0]
sp = duckdb.connect().execute(f"SELECT LOCUSTAG locustag, PHYLUM phylum, CLASS cls FROM read_parquet('{SP}')").df()
m = p.merge(sp, on="locustag", how="left").fillna({"phylum": "", "cls": ""})
# Owner ruling 2026-12-05: target calls in these classes are set to non-target. The raw clade_call in placements_detail.tsv is kept; the change is applied here.
OWNER_NONTARGET_CLASSES = {"Chytridiomycetes", "Mortierellomycetes"}
ruled = (m.clade_call == "target") & m.cls.isin(OWNER_NONTARGET_CLASSES)
m.loc[ruled, "clade_call"] = "nontarget_owner_2026-12-05"
man = pd.read_csv(io.StringIO(subprocess.run(["zstd", "-dc", "results/manifests/chunk_manifest.size4000.tsv.zst"], capture_output=True, text=True, check=True).stdout), sep="\t")[["locustag"]].merge(sp, on="locustag", how="left").fillna({"phylum": "", "cls": ""})
searched = man.groupby(["phylum", "cls"]).locustag.nunique()
rows = []
for (ph, cl), d in m.groupby(["phylum", "cls"]):
    t = d[d.clade_call == "target"]
    rows.append(dict(phylum=ph, **{"class": cl}, genomes_searched=int(searched.get((ph, cl), 0)), genomes_with_candidates=d.locustag.nunique(), target_proteins=len(t), target_genomes=t.locustag.nunique(),
                     other_side=int((d.clade_call == "decoy").sum()), unassigned=int((d.clade_call == "unassigned").sum()), outgroup_side=int((d.clade_call == "outgroup").sum()), owner_nontarget=int((d.clade_call == "nontarget_owner_2026-12-05").sum())))
T = pd.DataFrame(rows).sort_values(["target_proteins", "genomes_searched"], ascending=False)
T.to_csv("candidate_search/laccase/tables/step5_placement_by_class.tsv", sep="\t", index=False)
print(T.head(12).to_string(index=False)); print("owner non-target ruled", int(ruled.sum())); print("total target", T.target_proteins.sum(), "genomes", m[m.clade_call == "target"].locustag.nunique(), "queries", len(m))
