# Changed genomes: content check (2026-11-27)

Status: read-only check. No worktree file was changed. Not committed.
Labels: MEASURED = computed from files on 2026-11-27. UNVERIFIED = not tested.
Table: `2026-11-27-changed-genomes-content-check.tsv.zst` (23,376 rows, one per genome; changed genomes first).

## Method

- Genome set: `chunk_manifest.size4000.tsv.zst` in `DeltaGain_Fungi_wt_dnarepair/analysis/pathway_census/results/manifests/` (23,376 genomes). Phylum comes from `genomes.tsv.zst` in the same folder (all 23,376 found).
- For each genome I read two files completely: the `proteins_path` file (genome_annotation) and `Fungi_BFD_runs/seqdb/proteins/<sha1[:2]>/<locustag>.proteins.fa.gz`.
- A protein is the pair (first word of header, SHA-1 of the sequence with line breaks removed). I compared the two sets of pairs. File times were not used for the class.
- Classes: identical (pair sets equal); ids same, sequences differ (id sets equal, pair sets differ); ids differ (id sets differ); seqdb file missing; protein file missing.
- Run: SLURM array, 8 tasks, partition intel, 8 CPUs and 8 GB each, about 3 min per task (job 32519783). 0 read errors.
- Alias genomes: the manifest holds the OLD prefix, and the old-prefix seqdb file exists. So I compared old-prefix seqdb with the new-prefix protein file. All six are `ids differ` (every id differs). The new prefix has no seqdb file (as the earlier note says), so they count as changed.

## 1. Counts (denominator 23,376 genomes)

| Class | Genomes | Share |
|---|---|---|
| identical | 23,273 | 99.56% |
| ids same, sequences differ | 1 | 0.004% |
| ids differ (ids added and removed) | 102 | 0.44% |
| seqdb file missing | 0 | 0 |
| protein file missing | 0 | 0 |
| changed (sum of the two classes above) | 103 | 0.44% |

MEASURED:
- Of the 102 `ids differ` genomes, all 102 have both added and removed ids (none has only added or only removed).
- The one `ids same, sequences differ` genome is FAE26A5A (Colletotrichum lini): 1 of 12,831 proteins differs.
- The 103 changed genomes hold 1,006,019 proteins in the protein file; 908,667 (90.3%) of them are not in seqdb with the same id and sequence. Per genome the changed fraction has median 96.2%. Three genomes are below 50%: F86B372C (4,602 of 10,291), FA11D1CA (2,230 of 10,291), FAE26A5A (1 of 12,831). All other 100 genomes are above 50%.
- Protein file times of the 103: 2026-11-26 53, 2026-11-22 45, 2026-11-24 4, 2026-11-23 1. All seqdb files are 2026-11-06 19:00 to 20:30.

## 2. Phylum (changed genomes of the phylum / genomes of the phylum in the manifest)

| Phylum | Changed | Total | Share |
|---|---|---|---|
| Mucoromycota | 23 | 292 | 7.88% |
| Chytridiomycota | 6 | 83 | 7.23% |
| Basidiomycota | 39 | 3,242 | 1.20% |
| Ascomycota | 35 | 19,203 | 0.18% |
| All other phyla (14 named groups and 2 genomes with empty phylum, 556 genomes) | 0 | 556 | 0% |

The 14 named groups are Kickxellomycota, Microsporidia, Mortierellomycota, Glomeromycota, Neocallimastigomycota, Basidiobolomycota, Blastocladiomycota, Zoopagomycota, Entomophthoromycota, Monoblepharomycota, Aphelidiomycota, Olpidiomycota, Calcarisporiellomycota, Rozellomycota, plus 2 genomes with an empty phylum field (556 genomes in total). UNVERIFIED: why these groups were re-annotated.

## 3. Comparison with the earlier lists

MEASURED:
- 105-list (protein file time newer than seqdb file time, in this manifest): I recomputed it and get 105 genomes (11-26: 53, 11-22: 47, 11-24: 4, 11-23: 1). 103 of the 105 are content-changed. The other two have identical content: FA1FA69E (Rhizopus microsporus, file time 2026-11-22 15:22) and FF2B341B (Malassezia globosa, 2026-11-22 15:05). Their file was rewritten with the same proteins. So the content-changed list (103) is a subset of the 105-list, and the 105-list is not a subset of the content-changed list (2 extra).
- The six alias genomes are in both lists (6 of 6).
- The 90 failing genomes of the earlier note (`2026-11-27-extraction-failures-check.tsv.zst`, `reannotated_prefix` = no) are all content-changed (90 of 90), all in the `ids differ` class.
- The 103 changed genomes are: 90 failing, 6 alias, 6 other `ids differ` genomes with no extraction failure (F12A8562, F2D6BDBB, F395675B, F70654B3, F8A60E32, F96776E2), and 1 `ids same, sequences differ` genome (FAE26A5A).
- 135-list: the file list was not saved in the notes. I have only its 90 failing genomes and the six old prefixes. I cannot test the other 39 members. UNVERIFIED.

## 4. The gap (135 versus 105 or 103)

MEASURED: inside the 23,376 manifest genomes, content-changed = 103 and mtime-newer = 105. Nothing in the manifest gives 135 or 129. So the 24 to 32 extra genomes in the earlier count are not manifest genomes with a changed protein file (UNVERIFIED that they were counted that way; I do not have the list).

MEASURED, found while looking: the folder `Fungi_BFD_runs/genome_annotation` has 24,559 folders with a `predict_results/<folder>.proteins.fa.gz` path; 23,376 are the manifest paths. Of the other 1,183, 1,017 have a protein file and 166 have none. Of the 1,017, 978 have a time after 2026-11-07. I read the first protein id of each of these 978:
- 734 have a prefix that is in the genome table and in `chunk_excluded.tsv` (reason `has_proteins=False`). They have new annotations (11-22: 25, 11-23: 168, 11-24: 528, 11-26: 11, 11-27: 1, 11-21: 1) and no seqdb file (1 of the 734 has a seqdb file: not compared). These genomes are not in the census. They are not "changed" genomes. They are new proteomes.
- 244 have a prefix that is not in the genome table (242 without seqdb file, 2 with a seqdb file).
- The 25 (11-22) and 11 (11-26) genomes of the first group have the same dates as the 135-list (11-22 and 11-26). UNVERIFIED: that they explain the gap. They number 36, not 24 or 30, so this is at most a partial explanation.
- Owner choice: whether the census should include these 734 new proteomes.

## 5. Not done

- No fix and no rerun of any search, extraction or placement.
- Not compared: the 987 genomes excluded from the manifest; the genome_annotation folders outside the manifest (1,183).
- Sequence hash uses the sequence text with line breaks removed. Case and a trailing `*` were not normalized, so a difference only in case or `*` would count as changed. UNVERIFIED how many, if any, differ that way.
- Scratch files of this check (scripts, parts, manifest copy): `/bigdata/stajichlab/shared/projects/BFD/tmp_ccheck_20261127/`. I did not delete them.
