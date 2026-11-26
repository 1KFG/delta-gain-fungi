#!/usr/bin/env python3.12
"""Find and verify the review and primary papers used for the antioxidant / ROS step set.

One-off curation helper (not tested code). Needs network access to eutils.ncbi.nlm.nih.gov.
No PMID is written in this file. Each query is a title (or title words) searched in PubMed with
esearch; the PMIDs found are then read back with esummary. The curator reads the output and uses
a PMID only when the returned title is the paper that was meant.

Outputs in curation_scripts/antioxidant_ros/survey/:
  literature.tsv   key, query, n_hits, pmid, year, journal, first_author, title
  abstracts.txt    the PubMed abstract text (efetch, rettype=abstract) of every PMID in literature.tsv
A query with 0 hits, or with more than 3 hits, is written with an empty pmid (not usable as it is).

Run from analysis/pathway_census:
  /usr/bin/python3.12 curation_scripts/antioxidant_ros/literature.py
"""
import csv
import json
import time
import urllib.parse
import urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent
UA = {"User-Agent": "pathway-census-curation"}
EUT = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"

# key -> PubMed query. [ti] limits a phrase to the title.
QUERIES = {
    "aguirre2006_fungal_ros": 'Aguirre J[au] AND Hansberg[au] AND fungal responses[ti] AND reactive oxygen species[ti]',
    "aguirre2005_ros_development": 'Aguirre J[au] AND reactive oxygen species[ti] AND development[ti] AND microbial eukaryotes[ti]',
    "hansberg2012_fungal_catalases": 'Hansberg[au] AND fungal catalases[ti] AND phylogenetic origin[ti]',
    "zamocky2012_h2o2_enzymes": 'Zamocky[au] AND molecular evolution[ti] AND hydrogen peroxide degrading enzymes[ti]',
    "zamocky2014_perox_catalase": 'Zamocky[au] AND turning points[ti] AND peroxidase-catalase superfamily[ti]',
    "zamocky2009_fungal_katg": 'Zamocky[au] AND fungal[ti] AND "catalase/peroxidases"[ti]',
    "breitenbach2015_oxstress_fungi": 'Breitenbach[au] AND oxidative stress in fungi[ti]',
    "herrero2008_redox_yeast": 'Herrero E[au] AND redox control[ti] AND oxidative stress[ti] AND yeast[ti]',
    "miller2012_sod_review": 'Miller AF[au] AND superoxide dismutases[ti] AND ancient enzymes[ti]',
    "gleason2014_cu_only_sod5": 'Gleason[au] AND Candida albicans SOD5[ti] AND Cu-only[ti]',
    "frealle2005_mnsod_fungi": 'Frealle[au] AND manganese superoxide dismutase[ti] AND pathogenic fungi[ti]',
    "lambou2010_afum_sods": 'Lambou[au] AND Latge[au] AND superoxide dismutases[ti]',
    "nelson2011_prx_classes": 'Nelson KJ[au] AND peroxiredoxin family[ti] AND global classification[ti]',
    "mariotti2019_sec_fungi": 'Mariotti[au] AND selenocysteine[ti] AND fungal phyla[ti]',
    "takemoto2007_nox_fungi": 'Takemoto[au] AND Scott B[au] AND NADPH oxidases in fungi[ti]',
    "laraortiz2003_noxa": 'Lara-Ortiz[au] AND NADPH oxidase[ti] AND Aspergillus nidulans[ti]',
    "morel2009_fungal_gst": 'Morel M[au] AND fungal glutathione S-transferase system[ti]',
    "mcgoldrick2005_gst_fungi": 'McGoldrick[au] AND glutathione transferase-like proteins[ti] AND fungi[ti]',
    "biteau2003_sulfiredoxin": 'Biteau[au] AND Toledano[au] AND sulphiredoxin[ti]',
    "huh1998_alo1": 'Huh WK[au] AND D-erythroascorbic acid[ti] AND Saccharomyces cerevisiae[ti]',
    "huh1994_alo": 'Huh WK[au] AND "D-arabinono-1,4-lactone oxidase"[ti]',
    "josephhorne2001_fungal_respiration": 'Joseph-Horne[au] AND fungal respiration[ti]',
    "lemoan2009_frmsr": 'Le DT[au] AND "free methionine-R-sulfoxide reductase"[ti] AND 2009[dp]',
    "bello2012_egt1_ncrassa": 'Bello[au] AND ergothioneine[ti] AND Neurospora crassa[ti]',
    "pluskal2014_egt1_spombe": 'Pluskal[au] AND ergothioneine[ti] AND 2014[dp]',
    "culotta1997_ccs": 'Culotta[au] AND copper chaperone for superoxide dismutase[ti] AND 1997[dp]',
    "inoue1999_gpx_yeast": 'Inoue Y[au] AND glutathione peroxidase[ti] AND Saccharomyces cerevisiae[ti] AND 1999[dp]',
    "delaunay2002_gpx3_yap1": 'Delaunay[au] AND Toledano[au] AND thiol peroxidase[ti] AND H2O2 receptor[ti]',
    "park2000_prx_isoforms_yeast": 'Park SG[au] AND thiol peroxidase isoenzymes[ti] AND Saccharomyces cerevisiae[ti]',
    "liu2000_yhb1": 'Liu L[au] AND Stamler[au] AND flavohemoglobin[ti] AND yeast[ti]',
    "morano2012_yeast_stress": 'Morano[au] AND Grant CM[au] AND heat shock[ti] AND oxidative stress[ti]',
    "toledano2013_thiol_redox": 'Toledano[au] AND thioredoxin[ti] AND glutathione pathways[ti]',
    "luikenhuis1998_grx": 'Luikenhuis[au] AND glutaredoxins[ti]',
    "rodriguezmanzaneque1999_grx5": 'Rodriguez-Manzaneque[au] AND Grx5[ti]',
    "herrero2007_monothiol_grx": 'Herrero E[au] AND monothiol glutaredoxins[ti] AND 2007[dp]',
    "diaz2001_cat1_ncrassa": 'Hansberg[au] AND catalase[ti] AND Neurospora crassa[ti] AND large[ti]',
    "kawasaki_cata_catb": 'Kawasaki[au] AND Aguirre[au] AND catalase[ti] AND Aspergillus nidulans[ti]',
    "katg_magnaporthe": 'catalase-peroxidase[ti] AND Magnaporthe[ti]',
    "grant2001_gsh_yeast_review": 'Grant CM[au] AND glutaredoxin[ti] AND thioredoxin systems[ti] AND yeast[ti]',
    "sheehan2001_gst_classes": 'Sheehan D[au] AND glutathione transferases[ti] AND evolution[ti] AND 2001[dp]',
    "mcdonald2006_aox": 'McDonald[au] AND Vanlerberghe[au] AND "alternative oxidase"[ti] AND 2006[dp]',
    "cuonly_review": 'Culotta[au] AND Cu-only superoxide dismutases[ti]',
    "youseff2012_hcap_sod3": 'Youseff[au] AND "extracellular superoxide dismutase"[ti] AND Histoplasma[ti]',
    "sheng2014_sod_review": 'Sheng Y[au] AND superoxide dismutases[ti] AND superoxide reductases[ti]',
    "poole_prx_review": 'Perkins A[au] AND Poole[au] AND peroxiredoxins[ti] AND guardians[ti]',
    "garrido2002_gto": 'Garcera[au] AND omega class glutathione transferases[ti]',
    "choi1998_gtt": 'Choi JH[au] AND glutathione S-transferase[ti] AND Saccharomyces cerevisiae[ti] AND 1998[dp]',
    "lee2002_ahp1": 'Lee J[au] AND Toledano[au] AND alkyl hydroperoxide reductase[ti] AND yeast[ti]',
    "pedrajas2000_prx1_mito": 'Pedrajas[au] AND mitochondria[ti] AND peroxiredoxin[ti] AND Saccharomyces cerevisiae[ti]',
    "kho2006_srx_distribution": 'Basu MK[au] AND Koonin[au] AND sulfiredoxin[ti]',
    "fernandes2007_caaox": 'Huh WK[au] AND Kang SO[au] AND alternative oxidase[ti] AND Candida albicans[ti]',
    "egan2007_nox_magnaporthe": 'Egan[au] AND Talbot[au] AND NADPH oxidases[ti] AND rice blast[ti]',
    "ccp_review_volkov": 'Volkov[au] AND cytochrome c peroxidase[ti] AND complex[ti] AND 2011[dp]',
    "martins2018_ccp1": 'Martins D[au] AND English[au] AND Ccp1[ti]',
}


def get(url):
    for i in range(4):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=60) as r:
                return json.loads(r.read())
        except Exception:  # noqa: BLE001
            time.sleep(3 * (i + 1))
    raise RuntimeError(url)


def main():
    out = HERE / "survey" / "literature.tsv"
    out.parent.mkdir(exist_ok=True)
    found = []
    with open(out, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["key", "query", "n_hits", "pmid", "year", "journal", "first_author", "title"])
        for key, q in QUERIES.items():
            d = get(EUT + "esearch.fcgi?db=pubmed&retmode=json&retmax=5&term=" + urllib.parse.quote(q))
            ids = d["esearchresult"]["idlist"]
            n = int(d["esearchresult"]["count"])
            time.sleep(0.4)
            if n == 0 or n > 3:
                w.writerow([key, q, n, "", "", "", "", ""])
                print(key, n, "NOT USABLE")
                continue
            s = get(EUT + "esummary.fcgi?db=pubmed&retmode=json&id=" + ",".join(ids))["result"]
            time.sleep(0.4)
            for i in ids:
                r = s[i]
                fa = r["authors"][0]["name"] if r.get("authors") else ""
                w.writerow([key, q, n, i, r.get("pubdate", "")[:4], r.get("source", ""), fa, r.get("title", "")])
                found.append(i)
                print(key, n, i, r.get("pubdate", "")[:4], fa, r.get("title", "")[:90])
    ids = sorted(set(found), key=int)
    url = EUT + "efetch.fcgi?db=pubmed&rettype=abstract&retmode=text&id=" + ",".join(ids)
    with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=120) as r:
        (HERE / "survey" / "abstracts.txt").write_bytes(r.read())


if __name__ == "__main__":
    main()
