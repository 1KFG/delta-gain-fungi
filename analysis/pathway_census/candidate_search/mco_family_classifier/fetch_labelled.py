#!/usr/bin/env python3.12
"""Fetch reviewed UniProt multicopper-oxidase entries (REST, queries below) and assign family labels by annotation. Writes tables/labelled_sets.tsv and labelled/<family>.faa. Run from analysis/pathway_census.
Labels come from the UniProt protein name and EC number (reviewed entries; many are by similarity). Length >= 400 (>= 900 for ceruloplasmin-type) keeps full-length entries."""
import io, os, re, urllib.parse, urllib.request, pandas as pd
Q = {"fungal_mco": 'reviewed:true AND taxonomy_id:4751 AND (protein_name:"multicopper oxidase" OR protein_name:"laccase" OR protein_name:"ferroxidase")',
     "fungal_laccase_ec": 'reviewed:true AND ec:1.10.3.2 AND taxonomy_id:4751', "plant_laccase": 'reviewed:true AND ec:1.10.3.2 AND taxonomy_id:33090',
     "ascorbate_ox": 'reviewed:true AND ec:1.10.3.3', "metazoa_cp": 'reviewed:true AND ec:1.16.3.1 AND taxonomy_id:33208',
     "bact_mco": 'reviewed:true AND taxonomy_id:2 AND (protein_name:"copper oxidase" OR protein_name:"multicopper oxidase" OR protein_name:CueO OR protein_name:"copper resistance protein A")'}
F = "accession,organism_name,organism_id,ec,length,protein_name,sequence,lineage"
def get(q):
    u = "https://rest.uniprot.org/uniprotkb/stream?" + urllib.parse.urlencode({"query": q, "format": "tsv", "fields": F})
    return pd.read_csv(io.StringIO(urllib.request.urlopen(u, timeout=120).read().decode()), sep="\t")
parts = []
for k, q in Q.items():
    d = get(q); d["source"] = k; parts.append(d)
d = pd.concat(parts).drop_duplicates("Entry"); d.columns = ["acc", "organism", "taxid", "ec", "length", "name", "seq", "lineage", "source"][:len(d.columns)]
def fam(r):
    n, l, L = str(r["name"]).lower(), str(r["lineage"]), r["length"]
    if any(x in n for x in ["frataxin", "glxa", "pgef", "peptidoglycan", "bilirubin", "spore coat"]): return None
    if r.acc in {"Q55P57", "J9VY90", "J9VQZ4"}: return "cryptococcus_laccase"
    if "ceruloplasmin" in n or "hephaestin" in n or "zyklopen" in n: return "ceruloplasmin_type" if L >= 900 else None
    if "ascorbate oxidase" in n: return "ascorbate_oxidase_plant" if L >= 400 else None
    if "Fungi" in l and ("iron transport" in n or "iron multicopper" in n or "fet3" in n or "ferroxidase" in n): return "fungal_fet3_ferroxidase" if L >= 400 else None
    if "Viridiplantae" in l and ("laccase" in n or "diphenol" in n): return "plant_laccase" if L >= 400 else None
    if "Bacteria" in l: return "bacterial_mco" if L >= 400 and ("copper" in n or "mco" in n) else None
    if "Fungi" in l and L >= 400:
        if "Basidiomycota" in l: return "basidiomycete_laccase" if "laccase" in n else None
        if "Ascomycota" in l:
            if "laccase" in n and "multicopper" not in n: return "ascomycete_laccase"
            return "ascomycete_other_mco" if ("multicopper" in n or "oxidase" in n) else None
    return None
d["family"] = d.apply(fam, axis=1); d = d[d.family.notna()]
d.drop(columns=["seq", "lineage"]).to_csv("candidate_search/mco_family_classifier/tables/labelled_sets.tsv", sep="\t", index=False)
os.makedirs("candidate_search/mco_family_classifier/labelled", exist_ok=True)
for f, g in d.groupby("family"):
    open(f"candidate_search/mco_family_classifier/labelled/{f}.faa", "w").write("".join(f">{r.acc}|{f}\n{r.seq}\n" for r in g.itertuples()))
print(d.family.value_counts().to_string())
