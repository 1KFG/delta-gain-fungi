# Review of PLAN.md §8b (terpene_evolution), 2026-12-02

Source: a subagent run on the Opus model, read-only (no files edited). Brief: review the six §8b questions against the plan and the data files. Each point is marked **[fact]** (checked in the files or with a command), **[judgment]** (the reviewer's opinion), or **[unverified]** (not checked).

The plan was revised after this review. See PLAN.md §8c for what changed and which points were checked again. Two points in this review were wrong: the D1 median (the file gives 176 s, not 188 s), and the claim that `cug_pilot/compare/v5_genes.tsv` has a header only (it was an earlier file; the export has 1,172 gene rows now).

## The three most important issues

**1. Two different definitions of "terpene region" are mixed, so the denominators disagree.**
- [fact] `scripts/v5_terpene_counts.py` (§1) matches the exact token `terpene`. This gives 262,413 regions.
- [fact] `scripts/terpene_gene_pfam_join.sql` (D2) uses `products LIKE '%terpene%'`. That pattern also matches `terpene-precursor` regions. So the 3.7 M gene rows and the 1,028,077 biosynthetic genes come from a larger region set than §1.
- [fact] In the table-12 genomes, the exact token gives 3,012 terpene regions. The substring match gives 5,186, which is the D1 figure. So D1's "5,186 terpene regions" counts precursor-only regions too.
- Fix: Pick one definition. Then recount D1 and D2 and state which definition each number uses.

**2. The D1 cost estimate is about 8 times too low, and the pilot was 10 genomes, not 20.**
- [fact] 3 to 9 minutes × 1,143 genomes = 57 to 171 wall-hours. D1 calls these CPU-hours. At 8 CPUs that is about 460 to 1,370 CPU-hours. The 20-genome figure has the same unit error.
- [fact] `pilot_genomes.tsv` lists 10 genomes, and 10 genomes were run.
- [fact] The pilot timings are in `cug_pilot/results/timings.tsv`, run without `--cb-general` as in v5:
  - Wall time ranged from 69 to 877 s. Median about 188 s, mean 244 s. (Corrected: the file gives median 176 s.)
  - The outlier, F0004BF1 at 877 s, has 1,920 records but only 4.6 s of antiSMASH module time. So contig count drives its wall time.
  - Projection: 1,143 × 244 s ≈ 77 wall-hours ≈ 620 CPU-hours at 8 CPUs.

**3. The baseline features are circular with antiSMASH-derived labels, and the target label is not defined.**
- [fact] `functions` holds antiSMASH's own rule-hit names (T1TS, T2TS, phytoene_synt, and others). If the target is the antiSMASH product or subtype, the classifier learns the rules back.
- [unverified] Removing `functions` may not be enough. Several Pfam features (Terpene_synth_C, polyprenyl_synt, Lycopene_cycl) are probably also antiSMASH terpene rule profiles. The reviewer did not check the antiSMASH 8.0.4 rule files.
- [judgment] The plan never says what "product class" means for the 262k regions. The only label not set by the rules is the MIBiG best hit. That label is itself a KnownClusterBlast similarity, and 65% of the strong hits rest on one-protein MIBiG entries (§1).

## Question by question

**Q1. Is a 20-genome CUG pilot enough? What is the detection limit?**
- Answerable: yes. The pilot output exists.
- [fact] Quick check (not a full comparison): all 77 pilot regions match v5 exactly on genome, record, start, end and product list, across 10 of 10 genomes. Subtypes are not compared yet: `cug_pilot/compare/v5_genes.tsv` has a header only. The D1 gate also asks for a subtype match, so it is still open. (Corrected: the export had 1,172 gene rows by the time the plan was revised.)
- Detection limit [fact, arithmetic]: if 0 of n random genomes change, the 95% upper bound on the per-genome change rate is 1 − 0.05^(1/n):
  - n = 10: 26%
  - n = 20: 14%
  - n ≈ 300: 1%
  - The 32 pilot terpene regions give a per-region bound of about 9%. That bound is optimistic because regions in one genome are not independent.
- Wrong assumption [fact]: the pilot is not a random sample. All 1,164 table-12 genomes are Pichiomycetes. Of the 1,143 with terpene regions, 1,067 have only 2 or 3. [judgment] These are probably sterol-pathway genes, so the pilot tests a narrow gene set. That may be acceptable, because the population is equally narrow.
- Better test [judgment]: do a census instead of a sample. Translate all CDS in the 1,164 genomes with table 1 and with table 12. Run the antiSMASH terpene profile HMMs on both. Count rule hits that differ. This finds regions gained or lost in every genome without a rerun. [unverified] where the HMM files sit inside `/bigdata/stajichlab/shared/lib/antismash_db` or the container.

**Q2. Is a 94% Pfam join rate enough?**
- Answerable: yes, with data already on disk.
- [fact] The denominator is mixed: the 1,028,077 genes include 628,045 `biosynthetic-additional` rows and 400,032 `biosynthetic` rows. Report the join rate separately for core genes, and separately for TPS-subtype genes.
- [fact] Two causes are mixed in the 6%: the join uses `gene_id || '-T1'`. A missing row can mean the protein ID did not match (another transcript suffix, or a genome with no BFD proteins), or that the protein exists but has no Pfam domain.
  - First separate the two, using the BFD protein table or seqdb.
  - Then test whether the misses cluster by genome. Clustering by genome points to a pipeline gap, and a `gap_noprotein_folders.tsv` exists at the repo root (not read by the reviewer).
  - Only after that check contig-edge and partial gene models.
- [unverified] That `gene_id` is unique across genomes. The SQL assumes it.
- [judgment] A 6% gap biases the baseline only if it relates to the label. Check that, not the overall rate.

**Q3. Is `functions` a fair baseline feature? What split avoids circularity?**
- Well framed: no, until the target label is defined. See issue 3.
- Proposed design [judgment]:
  - Main features: Pfam counts only.
  - `functions`: an ablation only.
  - Target: compound class taken from the MIBiG entries themselves (carbon count or skeleton class), never from antiSMASH product or subtype.
  - Split: grouped by MIBiG reference entry, so test regions point to entries unseen in training. Cross this with a genus grouping (see Q5).
- [judgment] Expect very few positives. Only 74 distinct MIBiG terpene entries are hit [fact, §1].
- [judgment] T5 has the same flaw. "Known" status and structural match both depend on the gene being characterized.

**Q4. Do the D1 costs match `bgc_subset/summary/timings.tsv`? Are the bundle sizes right?**
- [fact] That file is the wrong reference. It holds 36 runs of 35 filamentous Ascomycota (Aspergillus, Penicillium, Fusarium and others), 500 to 4,408 s each, with Anig_CICC2151 run twice. These are larger genomes run with `--cb-general`, not Pichiomycetes. The pilot timings are the correct reference.
- Bundles [judgment]:
  - At a mean of about 244 s, a 1-hour job holds about 15 genomes. That gives about 76 jobs.
  - Pack the jobs by `n_records` from `genomes_v5.tsv.gz`, because wall time follows contig count (F0004BF1).
  - The pilot sbatch uses the `short` partition with `--time 2:00:00`. Keep the planned job sum at or below about 1.25 h so that outliers fit.
- [fact] Fix the CPU-hour label in D1 (issue 2).

**Q5. Which cross-validation grouping: genome, species or genus?**
- Answerable: yes. The taxonomy columns exist in `genomes_v5.tsv.gz`.
- [fact] The export has 24,606 genomes in 7,594 species and 1,699 genera.
  - The 20 largest species hold 7,230 genomes. These include *S. cerevisiae* (1,322), *Candidozyma auris* (1,257) and *F. oxysporum* (860).
  - 2,092 genomes are named "sp." or have no species name, so species groups are unreliable for them.
- [judgment]
  - Grouping by genome leaks near-identical strains.
  - Grouping by species is the minimum, but "sp." genomes can leak.
  - Use genus grouping as the main honest estimate. Report species grouping beside it.
  - Also keep one genome per species (or down-weight), or a few species will dominate the score.
  - Combine all of this with the MIBiG-entry grouping from Q3.

**Q6. Is Foldseek the right first step? What database does it need?**
- [fact] Foldseek is installed on HPCC: modules `foldseek/10-941cd33` and `foldseek/10-941cd33-gpu`.
- [fact] Pre-built databases are in `/srv/projects/db/foldseek` (9.7 GB): `pdb`, `afproteome` and `cath`. `/srv/projects/db/esm/esmfold2_weights` also exists.
- The plan's lines "not verified on HPCC" in §4 Stage 4 and §6 are out of date.
- [judgment] Foldseek should not be the first step. It needs a query structure, and most BFD proteins have none.
  - A cheaper first step is a sequence search against PDB SEQRES, with MMseqs2 or BLAST.
  - Then fold a capped subset with ESMFold, or use Foldseek's ProstT5 mode (sequence to 3Di).
  - Then run Foldseek against `pdb`.
  - [unverified] That ProstT5 weights are installed, and that `afproteome` is the AlphaFold model-organism set. If it is, it holds few or no fungal TPS and is not the right database for the "close model" question.
- [judgment] Q3a assumes BFD proteins map to UniProt accessions. Most BFD gene models are BFD's own predictions, so expect a low mapping rate. Measure it on a sample first.

## Smaller points

- [fact] The 631 TPS-specific Pfam hits outside terpene regions include 431 SQHop_cyclase hits. [judgment] These are probably oxidosqualene (lanosterol) cyclases, which belong to primary metabolism. Treat them separately from TPS candidates. The same applies to the roughly 33k SQHop genes inside regions when you define architectures (Q1a).
- [judgment] The thresholds in T2 (80%) and Stage 2 (90%) have no stated basis. T3 ("Dikarya only") rests on a snippet-level claim. Treat a non-Dikarya hit as a lead to check, as the plan already says.

## Key files (as listed by the reviewer)

- `analysis/terpene_evolution/PLAN.md`
- `analysis/terpene_evolution/scripts/terpene_gene_pfam_join.sql`
- `analysis/terpene_evolution/scripts/v5_terpene_counts.py`
- `analysis/terpene_evolution/cug_pilot/results/timings.tsv`
- `analysis/terpene_evolution/cug_pilot/compare/v5_genes.tsv`
