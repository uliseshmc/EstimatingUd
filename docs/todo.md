# Open items

Carried over from the 2026-09-24 audit of the script pipeline and the 2026-10-23 restructure review.
Items the restructure resolved are listed at the end so the history stays legible.

## Analysis decisions still open

### Mutation-rate means are unweighted across chromosomes
`ud mutability` (`mutrate_mean_sem`; until 2026-12-08 the code of
`04_summarystats_mutability.ipynb`) normalises per row with site weights, then averages across
chromosomes with a plain mean, so small high-mutability chromosomes are over-weighted. Use a
site-weighted mean across chromosomes or say so.

### The mask report of the download wrappers does not print the masked share
Kept open by the user on 2026-12-17. The report of `scripts/download/_env.sh` divides the masked
bases by the other characters of the Human rows, gaps included, over the first 200 fragments. For
`intergenic_RNA` on chromosome 22 it prints 44.9% where 54.5% of the Human bases are masked, and it
reaches 102.3% for distalIG on chromosome 15. The 17% and 22% quoted for utr5 and utr3 come from
the same division (`docs/by_chromosome/pipeline_downloaddata.md`). Not changed; to decide.

### `intergenic_RNA` holds more Human sequence than its table on chromosome 9, and less on Y, 19 and 20
Kept open by the user on 2026-12-17. Seen on 2026-12-15 in the count of the extraction (jobs
25047873 and 25049221) and not looked into: chromosome 9 holds 30% more Human sequence than its
table (3,074 Human records in 1,688 fragments) and chromosome 16 has 2,515 records in 1,497
fragments, so many blocks carry several Human records; chromosome Y holds half of its table (196
fragments from 638 rows), and chromosomes 19 and 20 hold 89% and 94%
(`docs/by_chromosome/pipeline_downloaddata.md`, "Intergenic RNA"). Of those fragments stage 3 kept 1,041 on
chromosome 9 and 806 on chromosome 16 (job 25069135; it skips a fragment where a species has
several records or none).

### Whether the intronsAR bases in annotated cds are also in the cds alignment
Kept open by the user on 2026-12-17. Noted by the review of that day and not looked at. The
intronsAR alignment holds the focal repeats inside exons, which across the whole genome are `other`
or `cds`: on chromosomes 19, 21 and 22, 0.9% to 3.3% of its bases. For that region the lower bound
of U_T is not counted on a subset of the upper one, and `numb_sites_ratio` of `ud compare-sites` is
too high by that much. A base that is in the intronsAR alignment and in the cds alignment would be
counted in both regions of the lower bound.

## Classes by coordinates (2026-11): status

Since 2026-11-24 `utr5`, `utr3` and `introns` are located from the annotation (`ud genic-coords`:
exons of each protein-coding gene's canonical transcript outside its CDS, 5' or 3' by gene strand;
introns = merged gene span minus those exons), and the four intergenic classes from
`ud intergenic-coords` (protein-coding genes only, 3 kb strand-aware proximal windows); notebook 01
and stage 2 are gone. All seven classes were extracted again, filtered and fitted on chr 1-22 + X,
and `ud constraint` and notebooks 02-05 were re-run on 2026-11-30 (U_d 7.17, trinucleotide model);
the alignment-quality branch was re-run on 2026-11-30 and 2026-12-01. `cds` and `intronsAR` were not
re-extracted: their fits are from 2026-10-26, and only their constraint changed, through the new
neutral reference. The results of the old classes (`introns5UTR`, `introns3UTR`, `introns_nonUTR`,
5 kb proximal windows) were not compared with the new ones; that comparison was dropped.

- **Leftovers.** Deleted on 2026-12-17: `<data root>/trial_step4/` (chr22 trial of 2026-11-24),
  `logs/constraint_tables_8regions/`, `methbase2_hg38_trial/` and the 38 job folders under
  `~/.claude-science-scratch/.claude-science/jobs/`. One of them held the only cluster copy of the
  old intergenic coordinate tables (written 2026-10-23 by notebook 01, since replaced by
  `ud intergenic-coords`); it went too (user's decision). The notebook that wrote them is in git
  history (`notebooks/01_location_inter_intragenic.ipynb`, removed in commit 1e3a6fa). The loose
  files in `~/.claude-science-scratch/` (code and docs snapshots of November, 3 MB) and
  `trial_RNAmask/` and `trial_allspecies/` in the data store were not part of the item and are
  still there.

## Environment

- `eti install` with cogent3-h5seqs 0.9.1 (ensembl_tui pins 0.7.3) is unverified. If it fails, see
  the fallback in `docs/by_chromosome/pipeline_downloaddata.md`.
- Whether `/opt/ohpc/pub/apps/micromamba` and `~/micromamba/envs/Udenv` are visible on compute nodes
  has not been checked with a job; the wrappers try `module load micromamba/2.0.2-2` first.

## Resolved by the restructure (2026-10-23)

- Repeat masking that failed at download for five regions: re-downloaded 2026-09-24; the download
  wrappers now print a mask report so it cannot go unnoticed again.
- Row accumulation across submodels and swapped alnstat names in stage 5: fixed in
  `by_chromosome/constraint.py`; covered by `tests/by_chromosome/test_stages.py`.
- Mean/SEM CSV layout: stage 5 no longer writes mean/sem files; the notebooks do, and
  `05_Ud_estimation.ipynb` now filters both `*_mean_sem.csv` files to their mean rows.
- `-mutmotif` flag that was ignored: removed, along with the extractor's `motif_length` argument,
  which was never set and so never truncated anything. `ud human-seq` wrote the full Human sequence
  until it was removed on 2026-12-17.
- Stale docs (`DATA_HUMCHIMPORANG115`, `filtered.fa`, `plot_*.ipynb`, coordinate file names),
  wrappers echoing unset variables, the `environment.yml` from an older env, `*.csv` ignored
  everywhere: rewritten.
- The committed trinuc constraint CSVs predated the final chromosome-1 pickles (differences up to
  0.07 for intronsAR chr9); superseded by the full rerun.

## Resolved by the classes by coordinates (2026-11)

- The UTR split did not delimit UTRs (cut at the first or last `?`, where cds and repeats are masked
  alike, so introns5UTR and introns3UTR were both about 6.7 Mb): replaced by `utr5`, `utr3` and
  `introns` located by coordinates (`ud genic-coords`).
- Intron alignments with no mask were handled three different ways by the three samplers: the
  samplers and stage 2 are removed.
- Notebook 01 labelled proximal 5' and 3' by coordinate order, ignoring gene strand, and its
  arithmetic broke for gaps between 5 and 10 kb: replaced by `ud intergenic-coords` (strand-aware
  labels, explicit rules for short gaps and chromosome ends, every position in exactly one class).

## Closed on 2026-12-17 (user's decision)

- `human_seq.fa` is shorter than the visible Human sequence in the raw fragments. Noticed
  2026-11-30 and never reconciled. On chr22 the trial-extraction check of 2026-11-24 counted the
  distinct Human positions that are not masked (`?`) in the raw fragments, using every Human record
  of every file: 7,613,009 (intergenicAR), 5,409,392 (distalIG), 412,272 (proximal5IG) and 353,964
  (proximal3IG). `ud human-seq` wrote 6,866,634, 4,678,618, 394,724 and 334,934 for the same
  chromosome (90%, 86%, 96% and 95%). The candidate cause, fragments with more than one Human
  record dropped when the species are renamed (41 intergenicAR and 40 distalIG files in the trial),
  was measured for `introns` only ("Fragments with more than one Human record are dropped", below)
  and not checked for the intergenic classes. Closed without an answer: the mutation rates stopped
  reading the file on 2026-12-08, and the user had it removed. Removed on 2026-12-17:
  `stages/human_seq.py`, the `ud human-seq` command, `scripts/slurm/03b_human_seq.sh`, the apps
  `gethumanseq_cds_unaligned` and `gethumanseq_noncds_aligned`, `regions.human_seq_fasta` and their
  tests (all in git history up to commit ad30b41), and from the data store the 216 `human_seq.fa`
  and 216 `human_seq_alnstat.txt` of the nine regions (2.7 GB; `intergenic_RNA` had none). The
  files of distalIG, proximal5IG, proximal3IG, intergenicAR and intronsAR were of the raw folders
  before the extraction of 2026-12-14 and cannot be made again.

- The "CpG" scale in both trinucleotide models was bound to omega: fixed on 2026-12-17. The entry
  as it stood, with what was done:

  `models.py`: `ssym_preds = gn + cpg + omega` then `cpgdecay = ssym_preds[-1]`, which is omega.
  `scales["CpG"]` is really "nonsynonymous". Stage 5 uses `expected_number_subs` and never reads the
  scales, so current constraint values are unaffected; anything calling `get_scaled_lengths` gets
  mislabelled quantities. Fix is `ssym_preds[-2]`, but it is a model change: decide before touching it.

  Done on 2026-12-17 (user's request): `cpgdecay = ssym_preds[-2]` in `GNC_CpG_ss` and `GT_CpG_ss`.
  `scales["CpG"]` is now the mask of the `(CG>TG | CG>CA)` parameter (15 exchanges in the codon
  model, 16 in the trinucleotide one; before, the 392 and 438 of omega). The masks of the thirteen
  rate parameters are the ones of before, and the log-likelihood of one alignment at the same
  parameter values is the same to the last digit in both models, so no fit has to be made again.
  Not checked: which scales a fit pickled before the change gives when it is loaded.

- Chromosome X stays in the per-chromosome tables (user's decision, 2026-12-17; the entry was
  "Remove chromosome X from the estimates", a note of 2026-12-08). X is out of everything that
  reaches a figure or U_obs since 2026-12-08: the mutation rates, region lengths and U_T
  (`ud mutability`, chromosomes 1-22), U_obs (`ud uobs`), and the mean and SEM of the constraint
  (`ud constraint`, through `constraint.used_constraint`). It stays a row of the `*_ENS` and
  `*_constraint` tables of `ud constraint` and of the table of `ud quality ens-spscore`
  (`regions.CHROMOSOMES_NO_Y`), which nothing downstream averages.
- U_obs is reported as the pair of bounds, and no single value between them is given (user's
  decision, 2026-12-17; the entry was "Two different definitions of "number of sites""). The
  constraint is estimated on the filtered alignments. U_T across the whole genome counts every
  annotated position of the Human genome and gives the upper bound; U_T on the sites in the
  trinucleotide model counts only the positions the constraint was measured on and gives the lower
  bound (user's decision of 2026-12-08). Under the gap flank of 6 they are 6.95 and 4.72. In the
  lower bound the one difference left between the two site counts is in cds: the genes whose Human
  coding length is not a multiple of three are in the constraint data and not in the count (6
  genes, 5,601 bases).
- Chromosome Y is kept and is not used (user's decision, 2026-12-17; the entry was "Chromosome Y in
  the coordinate-defined classes"). It stays in the coordinate tables and the download wrappers,
  and the arrays are not changed for it. No class defined by coordinates has a filtered Y alignment
  or a Y fit (`ud filter-noncds --chrm Y` stops with `'NotCompleted' object has no attribute
  'write'`; why every Y fragment is rejected was not checked), and `ud constraint`, `ud mutability`
  and `ud uobs` do not read Y. `docs/by_chromosome/pipeline_summary.md` (section 7) and `CLAUDE.md` say
  so.
- Entries taken off the open list on 2026-12-17 (user's decisions). Another document or a comment
  in the code may still cite one by its title; the text of each as it stood is in git
  (`git show ad30b41:docs/todo.md`).

  Done or overtaken, and deleted:

  - "The quality-aligned intergenicAR is no longer the neutral reference: code and tables to
    follow" (it was the first entry of "Analysis decisions still open"): `ud uobs` reads the table
    of `ud constraint` since 2026-12-17.
  - "U_T and U_obs under the gap-flank filter" and "Left after `triplet_coords` (2026-12-16)":
    both bounds were computed under the gap flank on 2026-12-17.
  - "The single-nucleotide model has no quality-aligned neutral reference" and "The quality-branch
    fit is only compared with intergenicAR itself": the quality branch is the neutral reference of
    nothing since 2026-12-15.
  - "intronsAR counts the positions of overlapping genes more than once": intronsAR is extracted
    from the merged gene table since 2026-12-09.
  - "`--mask_shadow` leaves a record with no focal repeat entirely unmasked": the two AR regions
    were extracted with `--strict_masking` on 2026-12-14, and stages 3 to 5 were run on them.
  - "After the RNA-masked extraction: stages 3 to 5, the intergenic RNA class and U_T", which held
    the "Plan to make `intergenic_RNA` a region": the stages were run, and the class is a region
    of the constraint and of both U_T.

  Taken off as they stood, not done:

  - "Chromosomes 7 and 19 lose the most sequence in the stage 3 filter": not investigated.
  - "Fragments with more than one Human record are dropped (about 1% of the intron sequence)":
    whether dropping them is intended was not decided.
  - "intronsAR has slightly negative constraint on two chromosomes": the rule stands (a negative
    constraint counts as 0); why some are negative is not explained.
  - "MethBase2 sperm HMRs: downloaded, not yet used": the union of the 161 methylomes and its
    intersection with the regions were made on 2026-12-17; which methylomes to keep was not
    decided.
  - "Figure legends cover bars" (notebooks 02 and 05).
  - From the entries deleted above: the comparison of the alignment inside each fit pickle with
    the file counted, on the 20 chromosomes other than 21 and 22; bringing
    `scripts/check_blocks_against_fragments.py` up to the raw folders of 2026-12-14; the wording
    "ten regions" in `pipeline_constraint_estimates.md`, `pipeline_summary.md` and
    `human_seqtodo_plan.md`; whether the `*_gapflank_6bpomitted*` tables and figures are tracked
    in git; whether the substitution rate differs inside and outside lncRNA genes.

## Closed on 2026-12-15 (user's decision)

- 0.17% of the aligned gene-region positions are missing from the `introns` extraction (measured
  2026-11-25: 2,218,722 of 1,295,103,486 positions over 14 chromosomes, none missing from `utr5`
  or `utr3`). Cause found for chromosome 22 on 2026-12-14: its 16,764 missing positions are one row
  of `genes_merged`, 22:20982268-20999032. Masking `mrna` or `cds` on a chimpanzee scaffold record
  of its first alignment block (KV421362.1:116383-130829) raises `ValueError: locations must be
  ordered smallest-> largest and >= 0` in `cogent3`, and `eti` then writes nothing for the row; no
  repeat or RNA gene name raises it. ensembl_tui 0.7.9 left no record of the failure, 0.7.10 writes
  one to `not_completed/`. Closed with the sequence still missing: introns were not extracted
  again. Not checked: that the missing positions of the other 13 chromosomes are rows lost the same
  way, and whether `--mask_ref` would avoid the error (`docs/by_chromosome/pipeline_downloaddata.md`, "The
  extraction of 2026-12-14").

### RNA genes masked in the three intergenic regions, strict masking in the two AR regions
Closed on 2026-12-15 (user's decision), with the extraction done and the stages after it not run.
Done on 2026-12-14 and 15: the list `RNA_allAR_1column.txt` is in the data root; `distalIG.sh`,
`proximal5IG.sh` and `proximal3IG.sh` pass it, without `--mask_ref`; `intergenicAR.sh` and
`intronsAR.sh` call `--mask_shadow` with `--strict_masking`; a chromosome 22 trial (job 25046915)
ran and was read (an earlier trial of the `--mask_ref` calls, job 25046809, was cancelled after six
minutes when the plan changed; its partial output is in `trial_RNAmask/`); the five regions were
extracted again with `REPLACE_EXISTING=1` (jobs 25047864 distalIG, 25047865 intergenicAR, 25047866
intronsAR, 25047867 proximal5IG, 25047869 proximal3IG; arrays 1-24, five tasks at a time) and all
120 tasks completed; `docs/by_chromosome/pipeline_downloaddata.md`, `docs/by_chromosome/pipeline_summary.md` and `CLAUDE.md`
describe the new calls. What was left was the entry "After the RNA-masked extraction", taken off the list on 2026-12-17. What
follows is the entry as it stood.

Before 2026-12-14 no `eti alignments` call masked an RNA gene. The list files held repeat types, `cds` and `mrna`, and
`eti` masks only the names of its list (`cds` and `mrna` are built from protein-coding genes). A
non-coding RNA gene was therefore counted as intron where it lies inside a protein-coding gene and as
intergenic elsewhere. Chromosomes 1-22, Human annotation (GENCODE 48), positions of each region as
`triplet_coords` builds them; "RNA exons" are the exons of all transcripts of `rRNA`, `snRNA`,
`scaRNA`, `snoRNA`, `ribozyme`, `miRNA`, `vault_RNA`, `misc_RNA` and `lncRNA` (lncRNA is 64.8 Mb of
their 65.6 Mb):

| Region | Region length (bp) | RNA exons (bp) | Share | lncRNA whole gene spans (bp) | Share |
| --- | --- | --- | --- | --- | --- |
| cds | 32,375,843 | 1,025,991 | 3.17% | 4,934,146 | 15.2% |
| utr5 | 3,150,405 | 237,549 | 7.54% | 710,348 | 22.5% |
| utr3 | 25,449,351 | 780,111 | 3.07% | 4,823,391 | 19.0% |
| introns | 609,365,883 | 8,633,914 | 1.42% | 79,402,144 | 13.0% |
| intronsAR | 541,176,850 | 4,518,894 | 0.84% | 68,413,588 | 12.6% |
| proximal5IG | 20,558,611 | 3,154,107 | 15.34% | 8,731,971 | 42.5% |
| proximal3IG | 17,188,205 | 906,686 | 5.28% | 4,791,090 | 27.9% |
| distalIG | 698,412,319 | 26,371,839 | 3.78% | 305,092,637 | 43.7% |
| intergenicAR | 766,204,448 | 17,692,008 | 2.31% | 364,363,933 | 47.6% |

The plan, for the constraint only (user's decisions of 2026-12-14):

- Five regions are extracted again in one round: distalIG, proximal5IG and proximal3IG with the
  RNA genes masked, intergenicAR and intronsAR with `--strict_masking`. cds, utr5, utr3 and
  introns are not extracted again.
- introns stay as they are: RNA genes are not masked in them and `introns.sh` is the committed
  wrapper, with `exons_allAR_1column.txt` (user's decision, taken last on 2026-12-14; for a few
  hours the plan masked the RNA genes in introns too). RNA genes inside protein-coding genes
  therefore remain intron sequence: 8.6 Mb of RNA exons, 79.4 Mb of lncRNA gene spans (table).
- Every region is masked from each species' own annotation, as all extractions were until now, so
  that the whole pipeline follows one rule. This replaces the decision of earlier the same day to
  pass `--mask_ref` (Human annotation only) for the RNA-masked regions; `eti` refuses
  `--mask_ref` together with `--strict_masking`, so the two AR regions could not have followed it.
- `lncRNA` is in the lists, so lncRNA genes are masked whole, introns included. The masked positions
  are therefore the gene spans of the table above, not the RNA exons.
- One new list in the data root; no existing list changes. `RNA_allAR_1column.txt`, for the three
  intergenic regions: twelve RNA gene biotype names (the nine of the table, `sRNA`, and `lincRNA`
  and `Y_RNA` for the other species, point 2 below), then the twelve lines of
  `allAR_1column.txt`. A second list written the same day for introns,
  `exons_RNA_allAR_1column.txt` (`mrna`, `cds`, the same twelve names, the same twelve lines), was
  deleted when introns left the plan.
- intergenicAR and intronsAR keep the RNA sequence that lies in focal repeats (accepted by the user;
  a `--mask_shadow` list could not remove it anyway). They are extracted with
  `--mask_shadow "$DATA/focalAR_1column.txt" --strict_masking`, so that a record with no focal
  repeat comes out entirely masked and no longer entirely unmasked (the open entry on
  `--mask_shadow`).
- A trial of chromosome 22 into a separate folder comes first (job 25046915, submitted
  2026-12-14: proximal5IG, introns and intergenicAR into `trial_allspecies/`; its introns part
  is of the call the plan no longer has). Then the raw folders of the five regions are replaced
  (`REPLACE_EXISTING=1`, 120 folders; user's decision).
- The plan ends there (user's decision). Stages 3, 4 and 5, the quality branch and the two
  documents that describe the calls are not part of it, so after the extraction the raw folders
  are of the new calls while every filtered alignment, fit, table and document is of the old
  ones, until those are run.

The trial (job 25046915, chromosome 22, 1 h 48 min, 8.1 GB at the peak), compared with the current
raw folders, which hold the same records:

- proximal5IG: every position inside a gene of the listed biotypes is masked in the record of the
  species that annotates it (Human `lncRNA`, `miRNA`, `misc_RNA`; chimpanzee `lincRNA`, `miRNA`,
  `misc_RNA`; orangutan `lncRNA`, `misc_RNA`; before, 167,167 Human `lncRNA` positions, 2,636
  chimpanzee `lincRNA` and 2,441 orangutan `lncRNA` positions were not). No orangutan `Y_RNA` gene
  lies in these records, so that name was not exercised. Masked Human positions go from 446,329 to
  613,596 of 882,003, and the columns where Human, Chimpanzee and Orangutan all hold a base (the
  stage 3 rule, fragments with one record of each) from 262,025 to 166,935: 36% fewer.
- intergenicAR: 177 records (46 Human, 47 chimpanzee, 42 orangutan, 42 gorilla) go from entirely
  unmasked to entirely masked and no other record changes. Columns passing the stage 3 rule go from
  4,562,930 to 4,545,543 (0.4% fewer).
- distalIG, proximal3IG and intronsAR were not in the trial.
- introns (a call the plan no longer has): one record of 493 failed, row 22:20982268-20999032. The
  names `mrna` and `cds` raise `locations must be ordered` on a chimpanzee scaffold record
  (KV421362.1); no RNA or repeat name does, and the lists of the five regions hold neither `mrna`
  nor `cds`. The current `introns/alldata_chrm22` has no fragment of that row either, with an empty
  `not_completed` folder: the row was already missing from the introns extraction, unrecorded. Not
  counted on the other chromosomes.

The extraction itself (read 2026-12-15): 120 of 120 tasks completed, no failed record in any
folder, and every folder holds as many fragments as before (distalIG 20,084, proximal5IG 14,836,
proximal3IG 12,612, intergenicAR 24,887, intronsAR 24,528). Longest task 5.7 h (distalIG), 10.8 GB
at the peak; 177 task-hours in all. On chromosome 22:

- The new proximal5IG and intergenicAR folders hold the trial's records exactly; in most files the
  records come in another order (`eti` writes a block's records in no fixed order).
- distalIG and proximal3IG: no position inside a gene of the listed biotypes is left unmasked in
  the species that annotates it, orangutan `Y_RNA` included (distalIG).
- intronsAR: no record of the three species is entirely unmasked (66 Human, 44 chimpanzee and 34
  orangutan records are entirely masked).
- Columns passing the stage 3 rule, against the length of the single-nucleotide filtered alignment
  of the earlier extraction: distalIG 3,347,880 -> 1,588,653 (53% fewer), proximal5IG 262,025 ->
  166,935 (36% fewer), proximal3IG 227,639 -> 173,222 (24% fewer), intergenicAR 4,562,930 ->
  4,545,543 (0.4% fewer). intronsAR has 5,888,129 now; its earlier figure was not counted before
  the folder was replaced, and its `singlent_filtered.fa` is dated 2026-10-26, before the
  extraction of 2026-12-09, so that file gives none.
- The percentage the wrappers' mask report prints is not the masked share of the Human bases (it
  reaches 102.3% for distalIG on chromosome 15; `docs/by_chromosome/pipeline_downloaddata.md`).

Checked on 2026-12-14, `ensembl_tui` 0.7.10:

- A gene biotype name masks the whole gene, from its start to its stop, introns included
  (`_annotation.gene_from_gene_record`). In memory, on the distal intergenic piece
  22:15,532,139-15,687,025, the nine names mask 93,066 bp, exactly the three lncRNA gene spans that
  touch it, one of which starts outside the piece. The eight other biotypes are single-exon genes, so
  for them the gene is the RNA. `eti` has no name for the exons of a non-coding gene.
- The names are matched exactly, case included. A name that is not a gene biotype of a species is
  looked up among that species' repeats, where none of the twelve matches anything (`lincRNA`,
  `Y_RNA` and `lncRNA` checked on chromosome 22 of the three species).
- Each species is masked from its own annotation, and stage 3 drops a column when any of the three
  sequences is not a base. The mask of a region is therefore the union of the three annotations.
- `--strict_masking` is a flag that goes with `--mask_shadow <list>`. Written in the place of
  `--mask_shadow`, as the two AR wrappers had it for a few hours, `eti` stops with "Got unexpected
  extra argument" before it touches the output folder (checked with the real install and chromosome
  22's table, nothing written); corrected the same day.

What the decisions cost:

1. **lncRNA as whole genes (decided).** The three intergenic regions lose 318.6 Mb of the Human
   genome, of which 30.2 Mb is lncRNA exon and 288.4 Mb (90.5%) lncRNA intron. Removing lncRNA
   exons only is not something a list can do: the exons would have to be
   taken out of the `--ref_coords` tables.
2. **The same RNA classes under other names in the other species (decided: both names added).**
   The chimpanzee annotation has no `lncRNA` gene: its 1,778 are `lincRNA` (gorilla: 482). The
   orangutan has 612 `lncRNA` genes and 718 `Y_RNA` genes, a biotype the Human annotation files
   under `misc_RNA`. `lincRNA` and `Y_RNA` are in the lists so that those genes are masked; in the
   Human annotation neither matches a gene or a repeat.
3. **The annotations are uneven.** Human has 36,492 lncRNA genes (GENCODE 48, manual curation), the
   other two species automated gene builds of 2020 and 2021. The union of the three masks is in
   practice the Human RNA genes plus the small RNA genes of the other two.
4. **The biotypes left out of the lists (decided).** `sRNA` (5 genes on chromosomes 1-22) is in.
   `TEC` (1,004 genes, 2.1 Mb of gene span), the three transcribed pseudogene biotypes (2,761 genes,
   25.5 Mb) and `rRNA_pseudogene` (469 genes, 0.05 Mb) are transcribed or RNA-derived, but are not
   annotated as RNA genes, and stay out. Nuclear tRNA genes are not a gene biotype of this
   annotation. The IG and TR segments (0.3 Mb) encode protein without being `protein_coding`, so
   they are intergenic here.
5. **Considered and dropped: `--mask_ref`.** It takes every mask of the list, repeats included, from
   the Human annotation only. On chromosome 22 it would have added to the filtered alignments the
   columns masked today through the chimpanzee or the orangutan annotation alone: 11.1% for
   distalIG, 13.7% for proximal5IG, 11.4% for proximal3IG and 11.6% for introns (single-nucleotide
   rule), most of them from the orangutan annotation.
