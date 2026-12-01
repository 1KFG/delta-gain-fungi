#!/usr/bin/python3.12
"""Term (c) of the stability rule for the pigment steps. Same definition as
dna_repair_placement/dr_exclusive.py: proteins in target of step S = proteins with an `assigned` row;
exclusive = not in the target set of any other step of the comparison set. Share = exclusive / in target.
Usage: pig_excl.py OUTDIR [carotenoid_root_variant: real|epa999]"""
import csv, sys, os
B = "/bigdata/stajichlab/shared/projects/BFD/"
RD = B + "DeltaGain_Fungi_wt_realdata/analysis/pathway_census/results/step5/carotenoid/"
EP = B + "DeltaGain_Fungi_wt_pigment/analysis/pathway_census/results/step5/epa999/carotenoid/"
S5 = B + "DeltaGain_Fungi_wt_step5b/analysis/pathway_census/results/step5/"
MEL = B + "DeltaGain_Fungi_wt_melanin/analysis/pathway_census/results/step5/melanin_dhn/pks_joint_id0.8/"
out = sys.argv[1]; var = sys.argv[2] if len(sys.argv) > 2 else "real"
CR = RD if var == "real" else EP
A = "assigned.PROVISIONAL.tsv"
steps = [  # (set, step, file)
 ("carotenoid","ggpp_synthase",CR+"ggpp_synthase/"+A),
 ("carotenoid","phytoene_synthase_v2",CR+"phytoene_synthase_v2/"+A),
 ("carotenoid","phytoene_desaturase",CR+"phytoene_desaturase/"+A),
 ("carotenoid","lycopene_cyclase_v2",CR+"lycopene_cyclase_v2/"+A),
 ("carotenoid","cart",CR+"cart/"+A),
 ("carotenoid","cars_v2",CR+"cars_v2/"+A),
 ("carotenoid","tsp3_v2",CR+"tsp3_v2/"+A),
 ("carotenoid","acaa",CR+"acaa/"+A),
 ("carotenoid","tsp2",CR+"tsp2/"+A),
 ("carotenoid","tdh_id80",CR+"tdh_id80/"+A),
 ("melanin_dhn","thn_synthase",MEL+"assigned.thn_synthase.PROVISIONAL.tsv"),
 ("melanin_dhn","hexaketide_pks",MEL+"assigned.hexaketide_pks.PROVISIONAL.tsv"),
 ("melanin_dhn","heptaketide_pks",MEL+"assigned.heptaketide_pks.PROVISIONAL.tsv"),
 ("melanin_dhn","ayg1",S5+"melanin_dhn/ayg1/"+A),
 ("melanin_dhn","t4hn_reductase",S5+"melanin_dhn/t4hn_reductase/"+A),
 ("melanin_dhn","t3hn_reductase",S5+"melanin_dhn/t3hn_reductase/"+A),
 ("melanin_dhn","scytalone_dehydratase_v2_allplace",S5+"melanin_dhn/scytalone_dehydratase_v2_allplace/"+A),
 ("melanin_dhn","laccase_abr2",S5+"melanin_dhn/laccase_abr2/"+A),
 ("melanin_dhn","mco_abr1",S5+"melanin_dhn/mco_abr1/"+A),
 ("melanin_ldopa","tyrosinase_v2_allplace",S5+"melanin_ldopa/tyrosinase_v2_allplace/"+A),
 ("melanin_ldopa","laccase_diphenol_v2_allplace",S5+"melanin_ldopa/laccase_diphenol_v2_allplace/"+A),
 ("melanin_ldopa","hppd_v2",S5+"melanin_ldopa/hppd_v2/"+A),
 ("melanin_ldopa","hmga",S5+"melanin_ldopa/hmga/"+A),
 ("melanin_ldopa","aspulvinone_e_synthase",S5+"melanin_ldopa/aspulvinone_e_synthase/"+A),
 ("melanin_ldopa","asp_melanin_tyrosinase",S5+"melanin_ldopa/asp_melanin_tyrosinase/"+A),
 ("mycosporine","ddgs_allplace",S5+"mycosporine/ddgs_allplace/"+A),
 ("mycosporine","omt_v2",S5+"mycosporine/omt_v2/"+A),
]
T = {}
for st, s, f in steps:
    T[(st, s)] = {r["protein_id"] for r in csv.DictReader((l for l in open(f) if not l.startswith("#")), delimiter="\t") if r["label"] == "assigned"}
def table(scope):
    """scope: function(setname)->bool for membership of the comparison group; returns rows."""
    rows = []
    for (st, s), P in T.items():
        grp = scope(st)
        if grp is None: continue
        others = {k: v for k, v in T.items() if k != (st, s) and grp(k)}
        if not grp((st, s)): continue
        ov = {k[1]: len(P & v) for k, v in others.items()}
        anyo = set().union(*[P & v for v in others.values()]) if others else set()
        ne = len(P) - len(anyo)
        top = sorted(((n, k) for k, n in ov.items() if n), reverse=True)[:3]
        rows.append([st, s, len(P), len(anyo), ne, round(ne/len(P), 3) if P else "NA",
                     ";".join(f"{k}:{n}" for n, k in top)])
    return rows
os.makedirs(out, exist_ok=True)
groups = {
 "within_set": lambda cur: (lambda k: k[0] == cur),
 "all_pigment": lambda cur: (lambda k: True),
 "melanin_dhn_plus_ldopa": lambda cur: (lambda k: k[0] in ("melanin_dhn","melanin_ldopa")) if cur in ("melanin_dhn","melanin_ldopa") else None,
 "pks_joint_tree": lambda cur: (lambda k: k[1] in ("thn_synthase","hexaketide_pks","heptaketide_pks")) if cur == "melanin_dhn" else None,
}
for name, g in groups.items():
    rows = []
    for (st, s), P in T.items():
        grp = g(st)
        if grp is None or not grp((st, s)): continue
        others = {k: v for k, v in T.items() if k != (st, s) and grp(k)}
        ov = {k[1]: len(P & v) for k, v in others.items()}
        anyo = set()
        for v in others.values(): anyo |= (P & v)
        ne = len(P) - len(anyo)
        top = sorted(((n, k) for k, n in ov.items() if n), reverse=True)[:3]
        rows.append([st, s, len(P), len(anyo), ne, f"{ne/len(P):.3f}" if P else "NA", ";".join(f"{k}:{n}" for n, k in top)])
    with open(f"{out}/excl_{name}.{var}.tsv", "w") as fo:
        fo.write("set\tstep\tproteins_in_target\tin_target_of_other_step\texclusive\texclusive_share\ttop_overlaps\n")
        for r in rows: fo.write("\t".join(map(str, r)) + "\n")
with open(f"{out}/inputs.{var}.tsv", "w") as fo:
    fo.write("set\tstep\tfile\tproteins_assigned\n")
    for st, s, f in steps: fo.write(f"{st}\t{s}\t{f}\t{len(T[(st,s)])}\n")
