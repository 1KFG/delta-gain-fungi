#!/usr/bin/env python3
"""Build melanin.manual.pairs.json: the manual items that the first apply pass left in the melanin REPORT.md (PROVISIONAL).

Every old string is cut from the CURRENT report (whole line or exact fragment) and must occur once. Every number in a new string
comes from numbers.json (recount_melanin_manual.py), not typed here. The "comment" field of each pair names the source and the
recompute command. The engine apply_report_text.py (2026-11-30-apply-report-text) reads id, section, old, new and ignores "comment".
Usage: make_manual_pairs.py --report REPORT.md --numbers numbers.json --out melanin.manual.pairs.json
Run with /usr/bin/python3.12.
"""
import argparse
import json

RECOUNT = ("/usr/bin/python3.12 /bigdata/stajichlab/shared/projects/BFD/DeltaGain_Fungi_wt_notes/docs/superpowers/notes/"
           "2026-11-30-melanin-manual-pairs/recount_melanin_manual.py --pc <wt_melanin>/analysis/pathway_census "
           "--calls <genome_calls.relabel.tsv> --out-dir <dir>  (run_dry.sh does all steps)")


def c(x):
    return f"{int(x):,}"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--report", required=True)
    ap.add_argument("--numbers", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    R = open(a.report, encoding="utf-8").read()
    N = json.load(open(a.numbers))
    pairs = []

    def line(prefix):
        ls = [l for l in R.split("\n") if l.startswith(prefix)]
        assert len(ls) == 1, (prefix, len(ls))
        return ls[0]

    def add(pid, section, old, new, comment, action="apply"):
        assert R.count(old) == 1, (pid, R.count(old), old[:80])
        pairs.append({"id": pid, "section": section, "old": old, "new": new, "comment": comment, "action": action})

    # ---------------------------------------------------------------- (1) section 6.3 bullets and Table 7d caption
    dh = N["dhn_only_classes"]
    q = lambda n: f'the class "{n}"' if n.startswith("(") else n
    lst = ", ".join(f"{q(n)} ({c(a_)} of {c(b)} species)" if i == 0 else f"{q(n)} ({c(a_)} of {c(b)})" for i, (n, a_, b) in enumerate(dh["rows"]))
    # order of Table 7b (species count, descending) is kept by the recount script
    new1 = (f"- Under the headline rules, DHN only is positive in {len(dh['rows'])} of the {N['classes_7b']['n_classes']} classes of Table 7b: "
            f"{lst}. It is 0 in the other {dh['n_zero']} classes. This counts species; the class \"(no label)\" mixes phyla.")
    add("mn01", "6.3 'Counts that stand out' bullet 1", line("- Under the headline rules, DHN only is positive in "), new1,
        "tables_relabel/four_class_by_class.tsv, columns species_DHN_only and n_species, classes with n_species >= 20 (Table 7b rows), sorted by n_species. "
        f"Old text (Eurotiomycetes 86 ... ) came from the earlier tables. Recompute: {RECOUNT}")
    ld = N["ldopa_only_classes"]
    bw = N["both_wide_classes"]["rows"]
    bh = N["both_headline"]
    new2 = ("- \"L-DOPA only\" is positive in " + " and ".join(f"{n} ({c(a_)} of {c(b)} species)" for n, a_, b in ld["rows"]) +
            f", and is 0 in the other {ld['n_zero']} classes of Table 7b. \"Both\" is 0 species and 0 genomes in every class and every order under the headline rules "
            f"({c(bh['species_both_in_7b'])} and {c(bh['genomes_both_in_7b'])} in the classes of Table 7b). Under the wide rule (`D_any` / `L_any`, "
            "`tables_relabel/four_class_by_class.D_any.L_any.tsv`) \"both\" is positive in " +
            "; ".join(f"{n} ({c(a_)} of {c(b)} species)" for n, a_, b in bw) + " and 0 in every other class of Table 7b.")
    add("mn02", "6.3 'Counts that stand out' bullet 2", line('- "Both" is positive in '), new2,
        "tables_relabel/four_class_by_class.tsv (species_LDOPA_only, species_both, genome_both), four_class_by_order.tsv (species_both, genome_both), "
        f"four_class_by_class.D_any.L_any.tsv (species_both). The old text listed 'both' counts of the earlier rules. Recompute: {RECOUNT}")
    nn = N["neither_all_classes"]
    new3 = (f"- \"Neither\" holds every species of {nn['n']} of the {N['classes_7b']['n_classes']} classes of Table 7b. The five largest are "
            + ", ".join(f"{n} ({c(b)} of {c(b)})" for n, b in nn["top5"]) + ". Classes with 90 % or more in \"neither\" are listed in Table 7d.")
    add("mn03", "6.3 'Counts that stand out' bullet 3", line('- "Neither" is 100 % or nearly so in '), new3,
        "tables_relabel/four_class_by_class.tsv: classes with n_species >= 20 and species_neither == n_species. "
        f"Old text (Pichiomycetes 664 of 666 ...) is from the earlier tables. Recompute: {RECOUNT}")
    bs = N["basidiomycota"]
    new4 = (f"- Basidiomycota: {c(bs['sp_ldopa_only'])} of {c(bs['n_species'])} species are L-DOPA only and {c(bs['sp_dhn_only'])} are DHN only "
            f"(Table 7a). No Basidiomycota genome has a placed PKS call ({c(bs['pks_placed_genomes']['thn_synthase'])} of {c(bs['n_genomes'])} genomes for "
            "`thn_synthase`, `hexaketide_pks` and `heptaketide_pks`; Table 3).")
    add("mn04", "6.3 'Counts that stand out' bullet 4", line("- Basidiomycota: 960 of "), new4,
        "tables_relabel/four_class_by_phylum.tsv (Basidiomycota row), step_presence_by_phylum.tsv. The old 960 of 1,655 is not in any current table. "
        f"Recompute: {RECOUNT}")
    # Table 7d caption
    g90 = N["dominant_7d"]["groups_at_90"]
    sh = N["dominant_7d"]["largest_dhn_only_share"]
    olist = "; ".join(f"{n} ({c(a_)} of {c(b)})" for n, a_, b in g90["DHN only/order"])
    old7d = line("Table 7d. ")
    i = old7d.index("MEASURED, computed from Tables 7b and 7c.")
    new7d = ("MEASURED (block `dominant` of `make_report_tables.py`, from `tables_relabel/four_class_by_class.tsv` and `four_class_by_order.tsv`; "
             "orders with 50 or more species are used here, Table 7c shows 100 or more). "
             f"No class reaches 90 % in \"DHN only\", \"L-DOPA only\" or \"both\", and no order reaches it in \"L-DOPA only\" or \"both\". "
             f"{len(g90['DHN only/order'])} orders reach 90 % in \"DHN only\": {olist}. "
             f"The largest \"DHN only\" share among classes is {sh['class'][0]}, {sh['class'][3]} % of species ({c(sh['class'][1])} of {c(sh['class'][2])}); "
             f"among orders it is {sh['order'][0]}, {sh['order'][3]:.1f} % ({c(sh['order'][1])} of {c(sh['order'][2])}).")
    add("mn05", "Table 7d caption", old7d[i:], new7d,
        "Same tables as the dominant block. The old sentence 'No group reaches 90 % in DHN only' is false: 8 orders reach 90 %. "
        f"Recompute: {RECOUNT}")

    # ---------------------------------------------------------------- (2) section 3, six alias genomes
    al = N["alias"]
    rows = {r["locustag"]: r for r in al["rows"]}
    bad = al["bad_prefix_genomes"]
    order5 = ["F8B45790", "FE750E90", "FE41F6C9", "FF465DA3", "F6D07108"]  # order of the old text
    assert set(order5) == set(bad), (order5, bad)
    ap_ = ", ".join(rows[g]["alias_prefix"] for g in ["F8B45790", "FE750E90", "FE41F6C9", "FF465DA3", "F6D07108"])
    parts = " + ".join(c(rows[g]["searched_n_proteins"]) for g in ["FE750E90", "F8B45790", "FE41F6C9", "FF465DA3", "F6D07108"])
    six_t, six_a = al["searched_with_table_prefix"][0]
    six = rows[six_t]
    old3 = line("- **The 5 re-annotated genomes.**")
    j0 = old3.index("**The 5 re-annotated genomes.**")
    j1 = old3.index("Our copy maps the new prefixes")
    new_head = (f"**The 6 re-annotated genomes (`prefix_aliases.tsv`, {al['n_alias_rows']} rows).** Five genomes were searched from protein files whose ids have a prefix that is "
                f"not the locus tag of the genome table: {c(al['bad_prefix_proteins'])} proteins ({parts}; `n_bad_id_prefix` in `searched.chunk*.tsv`; "
                f"`bad id prefixes {c(al['summary_txt_bad_id_prefixes'])}` in `summary.txt`) in FE750E90, F8B45790, FE41F6C9, FF465DA3 and F6D07108 "
                f"(new prefixes {ap_}). The headers of the current protein files of these five genomes give the same {c(al['current_files_ids_of_bad_prefix_genomes'])} proteins. "
                f"These genomes were re-annotated from new assembly versions and got new locus tags. The search covered all their proteins. "
                f"The sixth alias row, {six_t} (*{six['species']}*, alias prefix {six['alias_prefix']}), was searched under its table locus tag with {c(six_a)} proteins "
                f"(`n_bad_id_prefix` 0; the seqdb file has {c(six['seqdb_ids'])} ids with prefix {six_t}). Its file in `genome_annotation/` was rewritten on "
                f"{six['file_mtime_in_alias_table'][:10]}, after the search (summary written {al['search_summary_mtime'][:10]}), and now has {c(six['current_file_ids'])} ids with prefix {six['alias_prefix']}. "
                f"So the search read {c(al['searched_proteins_six'])} proteins in the six genomes, and the current six files hold {c(al['current_files_ids_six'])}. "
                f"It is UNVERIFIED whether the {c(six_a)} and {c(six['current_file_ids'])} proteins of {six_t} are the same annotation. ")
    add("mn06", "Section 3 bullet 'The 5 re-annotated genomes'", old3[j0:j1], new_head,
        "Protein counts: searched.chunk*.tsv (n_proteins, n_bad_id_prefix) of results/search/melanin_myco_full; sum of the five n_bad_id_prefix = summary.txt "
        "'bad id prefixes' = 39,700 (old text right for five). Current files: header counts of proteins_path in prefix_aliases.tsv (zcat | grep -c '>'). "
        f"Sixth genome: n_proteins 4,967, n_bad 0 in searched.chunk; seqdb file 4,967 ids prefix F3547434; current file 4,968 ids prefix F201F649. Recompute: {RECOUNT}")
    hr = N["alias_hit_rows"]
    npl = N["not_placed"]
    old_rows = line("- Rows lost in placement")
    mb = hr["melanin_by_step"]
    new_rows = (f"- Rows lost in placement (MEASURED; counts of candidates minus placed rows in the runs of Table 2): {c(npl['total'])} melanin hit rows were not placed "
                f"(`ayg1` {npl['by_step']['ayg1']}, `hppd` {npl['by_step']['hppd']}, `tyrosinase` {npl['by_step']['tyrosinase']}). "
                f"{c(hr['melanin_total'])} of them carry an alias prefix of a re-annotated genome (`ayg1` {mb['ayg1']}, `hppd` {mb['hppd']}, `tyrosinase` {mb['tyrosinase']}; "
                f"candidates files of the full search), and the protein file for the new prefix is missing for placement. The cause of the other "
                f"{npl['by_step']['hppd'] - mb['hppd']} `hppd` rows was not checked (UNVERIFIED). The 6 genomes have no placed call for any step (Table 8, section 6.4).")
    add("mn07", "Section 3 bullet 'Rows lost in placement'", old_rows, new_rows,
        "not placed = candidates - target - decoy - other - unassigned in other_steps_summary.tsv (ayg1), .v2.tsv (hppd_v2), .allplace.tsv (tyrosinase_v2_allplace); "
        "alias hit rows = candidates.chunk*.zst rows with an alias prefix (13 rows in all steps: 9 melanin, 4 mycosporine; 11 to FE41F6C9, 1 to F8B45790, 1 to F6D07108, as in the old bullet). "
        f"Old text said hppd 5 had an alias prefix; the files give 3 (the old text counted 11 melanin alias rows). Recompute: {RECOUNT}")

    # ---------------------------------------------------------------- (3) Table 2 labels (rows inside the generated 'placement' block)
    add("mn08", "Table 2 row hppd (generated block)", "| `hppd` | `hppd_v2` | 20,103 |", "| `hppd` | `hppd_v2` (family present) | 20,103 |",
        "steps.tsv role of hppd = family_present; the proposed make_report_tables.py patch writes this label, so a later generator run keeps it.")
    add("mn09", "Table 2 row hmga (generated block)", "| `hmga` | `hmga` | 2,313 |", "| `hmga` | `hmga` (family present) | 2,313 |",
        "steps.tsv role of hmga = family_present; same note as mn08.")

    # ---------------------------------------------------------------- (4) citations of tables/ that now hold the new numbers
    cites = [
        ("mn10", "Table 3 caption", "MEASURED (`tables/step_presence_by_phylum.tsv`). The 8 phyla", "MEASURED (`tables_relabel/step_presence_by_phylum.tsv`). The 8 phyla"),
        ("mn11", "Figure 1 note", "are in `tables/step_presence_by_class.tsv`.", "are in `tables_relabel/step_presence_by_class.tsv`."),
        ("mn12", "Section 6 intro", "All counts are MEASURED from `tables/`, and all rules", "All counts are MEASURED from `tables_relabel/`, and all rules"),
        ("mn13", "Table 4 caption", "MEASURED (`tables/species_collapse.tsv`, `species_most_genomes.tsv`)", "MEASURED (`tables_relabel/species_collapse.tsv`, `species_most_genomes.tsv`)"),
        ("mn14", "Table 5 caption (rule counts)", "MEASURED counts (`tables/rule_counts.tsv`)", "MEASURED counts (`tables_relabel/rule_counts.tsv`)"),
        ("mn15", "Table 5 caption (PKS union)", "the union is 5,523 genomes (`tables/pks_union.tsv`)", "the union is 5,523 genomes (`tables_relabel/pks_union.tsv`)"),
        ("mn16", "Table 6 caption", "MEASURED (`tables/sensitivity_four_class.tsv`)", "MEASURED (`tables_relabel/sensitivity_four_class.tsv`)"),
        ("mn17", "Section 6.3 'By clade' intro", "are in `tables/four_class_by_*.tsv` and not here", "are in `tables_relabel/four_class_by_*.tsv` and not here"),
        ("mn18", "Table 7a caption", "MEASURED (`tables/four_class_by_phylum.tsv`)", "MEASURED (`tables_relabel/four_class_by_phylum.tsv`)"),
        ("mn19", "Table 7b caption", "MEASURED (`tables/four_class_by_class.tsv`). The same table for the wide and strict rules is in `tables/four_class_by_class.D_any.L_any.tsv` and `.D_route.L_route.tsv`.",
         "MEASURED (`tables_relabel/four_class_by_class.tsv`). The same table for the wide and strict rules is in `tables_relabel/four_class_by_class.D_any.L_any.tsv` and `.D_route.L_route.tsv`."),
        ("mn20", "Table 7c caption", "MEASURED (`tables/four_class_by_order.tsv`; 35 orders", "MEASURED (`tables_relabel/four_class_by_order.tsv`; 35 orders"),
        ("mn21", "Table 8 caption", "(`tables/reannotated_5_hit_rows.tsv`)", "(`tables_relabel/reannotated_5_hit_rows.tsv`)"),
    ]
    for pid, sec, o, n in cites:
        add(pid, sec, o, n, "tables_relabel/ holds the new numbers (the blocks are generated from it; cmp with tables/ shows the files differ, except pks_union.tsv and species_most_genomes.tsv, "
            "which are byte-equal in both folders: the citation names tables_relabel/ for one source only).")
    meth = line("| Summary tables |")
    add("mn22", "Section 11 file table row 'Summary tables'", meth,
        "| Summary tables | `reports/melanin/bin/relabel_rules.py` (rule columns from placed steps) then `reports/melanin/bin/summarise_calls.py` -> `reports/melanin/tables_relabel/*.tsv` (current). "
        "`reports/melanin/tables/` holds the earlier tables (before the stability-rule labels); `tables_mco_only/` holds the earlier rules with the Fet3 filter |",
        "Table 'Methods' of section 11; relabel note 2026-11-29 section 3 names the two table sets.")

    # ---------------------------------------------------------------- (5) Why D_route is small (numbers recomputed; source changed)
    rg = {r["route"]: r for r in N["route_gap"]["rows"]}
    oldw = line("Why `D_route` is small")
    neww = (f"Why `D_route` is small (MEASURED, `route_gap_placed.tsv` in `docs/superpowers/notes/2026-11-30-melanin-manual-pairs/` of `wt_notes`, from the per-genome table of "
            f"`build_genome_calls.py` and `relabel_rules.py`; `tables_relabel/route_gap_t3hn.tsv` is a copy of the earlier table that required `t4hn_reductase` and `ayg1` and is not used): "
            f"{c(rg['pks_heptaketide']['genomes_with_those_steps'])} genomes have `heptaketide_pks` and `scytalone_dehydratase` placed, and {rg['pks_heptaketide']['of_which_with_t3hn_reductase']} of them has a placed `t3hn_reductase`. "
            f"For the hexaketide route the numbers are {c(rg['pks_hexaketide']['genomes_with_those_steps'])} and {rg['pks_hexaketide']['of_which_with_t3hn_reductase']}. "
            f"For route (a), {c(rg['pks_thn']['genomes_with_those_steps'])} genomes have `thn_synthase` and `scytalone_dehydratase`, and {c(rg['pks_thn']['of_which_with_t3hn_reductase'])} of them also have `t3hn_reductase`. "
            f"The `t3hn_reductase` target holds {c(N['route_gap']['t3hn_sordariomycetes'])} Sordariomycetes genomes of its {c(N['route_gap']['t3hn_genomes'])} genomes.")
    add("mn23", "Section 6.2 'Why D_route is small'", oldw, neww,
        "All numbers equal the numbers already in the report (1,219 / 0; 559 / 1; 2,713 / 1,968; 2,187 of 2,199): recomputed from genome_calls.relabel.tsv. The old 491 and 2,593 are no longer in the report; "
        f"they are the counts under the earlier rule (hexaketide + ayg1 + t4hn_reductase + scytalone = {N['route_gap']['old_rule_counts']['pks_hexaketide_old_hex_ayg1_t4hn_scytalone']}; "
        f"thn + t4hn_reductase + scytalone = {N['route_gap']['old_rule_counts']['pks_thn_old_thn_t4hn_scytalone']}), both re-derived. Only the source text changes here. Recompute: {RECOUNT}")

    # ---------------------------------------------------------------- (6) other sentences that disagree with the new tables
    o4 = "for the hexaketide route 559 genomes and 1 (section 6.3)."
    add("mn24", "Section 1 item 4", o4, "for the hexaketide route 559 genomes and 1 (section 6.2).",
        "The sentence is in section 6.2 ('Why D_route is small'), not in 6.3.")
    dt = N["dothideomycetes"]
    o5 = "Read the Dothideomycetes row with section 4.2: 2,550 genomes have a PKS hit row and 5 have a placed call."
    add("mn25", "Figure 1 caption", o5,
        f"Read the Dothideomycetes row with section 4.2: {c(dt['thn_hit_row'])} genomes have a `thn_synthase` hit row and {dt['thn_placed']} have a placed `thn_synthase` call "
        f"({c(dt['any_pks_hit_row'])} have a hit row for any of the three PKS HMMs and {dt['any_pks_placed']} have a placed call for any of the three PKS steps).",
        f"genome_calls.relabel.tsv, CLASS == Dothideomycetes (2,724 genomes): hit_thn_synthase 2,550; any of 3 PKS hit columns 2,558; placed thn_synthase 5; D_pks 15. The old caption said 'PKS hit row' for the 2,550 thn_synthase rows. Recompute: {RECOUNT}")
    o6 = "The strict route rule needs 4 or 5 steps placed; the headline needs one PKS placed."
    add("mn26", "Section 6.5 bullet 1", o6,
        f"The strict route rule needs {N['roles']['strict_route_placed_steps']} steps placed (one PKS step, `scytalone_dehydratase` and `t3hn_reductase`); the headline needs one PKS placed.",
        "relabel_rules.py ROUTES: every route has 3 placed steps. '4 or 5' counted t4hn_reductase and ayg1, which are family present now.")
    o7 = "(2) BFD data fix for the five re-annotated genomes (the BFD owner's call)."
    add("mn27", "Section 8 open item 2", o7, f"(2) BFD data fix for the {N['alias']['n_alias_rows']} re-annotated genomes (the BFD owner's call).",
        "prefix_aliases.tsv has 6 rows (the sixth, F3547434, was added 2026-11-27). The date-2026-11-24 decision rows above it keep their own wording.")

    stale = [
        {"phrase": "960 of 1,655", "max": 0}, {"phrase": "No group reaches 90", "max": 0}, {"phrase": "no group reaches 90", "max": 0},
        {"phrase": "86 of 564", "max": 0}, {"phrase": "(664 of 666)", "max": 0}, {"phrase": "850 of 1,613", "max": 0}, {"phrase": "425 of 742", "max": 0},
        {"phrase": "39,700 proteins in 5 genomes", "max": 0}, {"phrase": "The 5 genomes have no placed call", "max": 0},
        {"phrase": "The 5 re-annotated genomes.**", "max": 0}, {"phrase": "five re-annotated genomes", "max": 0},
        {"phrase": "4 or 5 steps placed", "max": 0}, {"phrase": "2,550 genomes have a PKS hit row", "max": 0},
        {"phrase": "1,214", "max": 0}, {"phrase": "2,593", "max": 0}, {"phrase": "1,892", "max": 0}, {"phrase": " 491 ", "max": 0},
        {"phrase": "(section 6.3).", "max": 1, "note": "item 5 of section 1 cites 6.3 for L_route 250 (right: 6.3 shows it)"},
        {"phrase": "`tables/", "max": 0},
        {"phrase": "tables/step_presence", "max": 0}, {"phrase": "tables/four_class", "max": 0}, {"phrase": "tables/sensitivity", "max": 0}, {"phrase": "tables/rule_counts", "max": 0},
        {"phrase": "the 5 above and 45 more", "max": 1, "note": "section 10: not recomputed (UNVERIFIED); may need 6 above and 44 more, or no change"},
        {"phrase": "any of the 9 DHN steps (not placed)", "max": 1, "note": "D_hit_any definition (search-hit level; 9 DHN HMMs are searched): right as written"},
        {"phrase": "read as \"family present\"", "max": 1, "note": "decision-table row of 2026-11-24 for hmga: historical owner wording"},
    ]
    spec = {"set": "melanin-manual", "meta": {"status": "PROVISIONAL", "date": "2026-11-30",
            "target": "wt_melanin analysis/pathway_census/reports/melanin/REPORT.md after commit 135ab91 (first apply pass)",
            "recount": RECOUNT, "note": "No pair edits the report by itself. The engine dry run on a copy in $SCRATCH checks that every old string occurs once."},
            "pairs": pairs, "stale": stale}
    json.dump(spec, open(a.out, "w", encoding="utf-8"), indent=1, ensure_ascii=False)
    print(f"wrote {a.out}: {len(pairs)} pairs, {len(stale)} stale phrases")


if __name__ == "__main__":
    main()
