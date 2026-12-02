# Mycosporine gain/loss after the relabel of 2026-11-29: check, no rerun

Date: 2026-11-30. MEASURED. Calls PROVISIONAL.

Owner rulings of 2026-11-29: `omt` is a target step again (old omt_v2 placement for the percent values); `ddgs` stays modelled (dagger kept). The 254 Fet3 dual-hit proteins do not apply to mycosporine.

Check: `bin/make_calls_table.py` was run again with `../mycosporine/steps.config.tsv` (same sources: `ddgs_allplace` and `omt_v2` assigned files of `DeltaGain_Fungi_wt_step5b`, file dates 2026-11-25 and 2026-11-24) into `$SCRATCH`. `cmp` of the new `calls_pre_drop.tsv` with `../mycosporine/calls_pre_drop.tsv`: identical. The tree, dropped tips, model, seeds and null settings are the same. So `ASR`, events, null and Pagel results of `../mycosporine/` are unchanged and were not rerun.

Result: ddgs 8 gains, 139 losses, 111 uncertain; omt 3 gains, 152 losses, 93 uncertain; co-loss 79 against null mean 16.68 (q 0.002). Same as `../mycosporine/RUN.md`.
