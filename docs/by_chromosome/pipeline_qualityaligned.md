# Alignment quality: fitting the best-aligned windows

Note of 2026-12-15: the fit of this branch is no longer to be the neutral reference of the
constraint (user's decision). The constraint and U_obs are to be measured against the stage 4
intergenicAR fit, and the branch need not be run for any result. The text below describes the code
as it is: `ud constraint --neutral quality` still exists, and `ud uobs` still reads its table until
it is changed (`docs/todo.md`, first entry of "Analysis decisions still open"). The branch is left
in place and not used (user's decision, 2026-12-15).

What replaced it, also on 2026-12-15, is the gap flank of stage 3 (`docs/by_chromosome/pipeline_filtering.md`):
every non-cds region, intergenicAR included, loses the 6 columns on each side of every gap, so the
neutral reference and the other regions go through the same filter. Three things below changed with
it and are not rewritten:

- Stage 3 files are named `trinucleotide_filtered_gapflank_6bpomitted.fa`; the comparisons of this
  document with "the stage 3 filter" and "the stage 4 intergenicAR fit" are with the filter used
  before, `omit_degenerates` on the whole fragment.
- `ud constraint --neutral quality` now reads the gap-flank fits of the other regions and writes
  tables whose names end in `_qualityneutral_window60_qualitythreshold0.5_gapflank_6bpomitted.csv`.
  That pairs regions filtered with the flank with an intergenicAR filtered by sp_score windows; it
  is not a result. The existing `trinuc_*_qualityneutral_window60_qualitythreshold0.5.csv` tables
  are of the earlier filter on both sides and are not overwritten.
- The steps of this branch (`masked-databank`, `filter-spscore`, `fit-spscore`, `ens-spscore`) do not
  use the gap flank.

These instructions assume `docs/by_chromosome/pipeline_downloaddata.md` is finished (`Udenv` active,
`DATA_HUMCHIMPORANGOR114` set, raw `eti` output under `<region>/alldata_chrm<chr>/`). The
branch does not depend on stages 1 to 5; it reads the raw intergenicAR fragments directly.

The main pipeline (`docs/by_chromosome/pipeline_filtering.md`) removes masked and gapped columns but keeps
every remaining column whatever the local alignment quality. Mis-aligned stretches look like
excess divergence and inflate the neutral rate matrix that every constraint is measured
against. This branch keeps only the windows of intergenicAR whose sum-of-pairs score beats a
threshold and refits the trinucleotide model on them, so the fit can be compared with the
stage 4 intergenicAR fit. `ud constraint` reads its output only when asked to:
`ud constraint --neutral quality` (step 5 below) uses the fit as the neutral reference, and U_obs
(`ud uobs`) is built on that constraint.

Three `ud quality` commands, implemented in `src/estimating_ud/by_chromosome/quality.py`, run in
order per chromosome; a fourth summarises the fits of every chromosome in one table. A
fifth, `masked-concat`, is a side product described at the end.

```
ud quality masked-databank --chrm $chr
ud quality filter-spscore  --chrm $chr --window 60 --threshold 0.5
ud quality fit-spscore     --chrm $chr --window 60 --threshold 0.5
ud quality ens-spscore                 --window 60 --threshold 0.5
```

`--window` and `--threshold` default to `regions.QUALITY_WINDOW` (60) and
`regions.QUALITY_THRESHOLD` (0.5).

## Step 1: one gap-preserving file per fragment

```
ud quality masked-databank --chrm $chr
```

For intergenicAR, intronsAR and distalIG (`regions.MASKED_REGIONS`), every fragment in
`<region>/alldata_chrm<chr>/` is renamed to Human/Chimpanzee/Orangutan, then

- `omit_degenerates(gap_is_degen=False, motif_length=1)` removes columns holding a masked
  `?` or a non-ACGT symbol but keeps gaps, which `sp_score` needs for its gap penalties;
- `omit_gap_pos(allowed_frac=0.90)` removes the columns that are gaps in every species. With
  three sequences a column is 0, 1/3, 2/3 or 3/3 gaps, so 0.90 only catches the all-gap
  columns; on chromosome 22 these are 59-69% of the raw columns and `sp_score` skips them
  anyway, so dropping them makes every window the same number of scorable columns.

Each filtered fragment is written to `<region>/nonmasked_alldata_chrm<chr>/` with its
original file name. Fragments that end up empty go to the data store's `not_completed`
list instead of a file. The raw `alldata_chrm<chr>` folders are read only.

This step never overwrites. The apps write through scinexus `apply_to`, which skips every
fragment whose output already exists in the folder, so running it again over existing
`nonmasked_alldata_chrm<chr>` folders finishes in seconds and changes nothing (seen on
2026-11-30). After the raw fragments change, delete the three regions' `nonmasked_alldata_chrm*`
folders first. Fragments whose names are new would otherwise be added next to the old files.

## Step 2: keep the windows above the sp_score threshold

```
ud quality filter-spscore --chrm $chr --window 60 --threshold 0.5
```

Only intergenicAR (`regions.QUALITY_REGIONS`) is processed. Each file in
`intergenicAR/nonmasked_alldata_chrm<chr>/` goes through `apps.filter_windows_spscore` and
then `omit_degenerates(motif_length=3)`; the completed results are concatenated into

```
intergenicAR/quality_aligned_chrm<chr>/trinucleotide_filtered_window<W>_qualitythreshold<T>.fa
```

`filter_windows_spscore` cuts the fragment into non-overlapping windows of `--window`
columns and scores each with cogent3's `sp_score` (`calc="JC69"`, `gap_insert=12`,
`gap_extend=1`). The score turns each pairwise distance into an estimated number of
unchanged positions, subtracts the affine gap penalty, and sums over the three species pairs,
so three identical gap-free sequences score `3 * window` and gap-dominated windows go
negative. The threshold is not given as a score but as a fraction, `--threshold`: it is the
`sp_score` of a synthetic alignment with the same species in which two sequences are all `A`
and the third has `round(window * threshold)` bases followed by gaps. With the defaults the
threshold is 36 against a maximum of 180. Windows scoring above it are kept and joined end
to end; the trailing partial window is always dropped; windows `sp_score` cannot score are
dropped; a fragment with no passing window returns `NotCompleted` and is skipped.

`omit_degenerates(motif_length=3)` then removes every trinucleotide with a gap, so the file
is comparable to the `trinucleotide_filtered.fa` of stage 3. Keep `--window` a multiple of 3:
the kept windows are concatenated before the trinucleotide filter, and any other width
shifts the reading frame at every window boundary.

No `_alnstat.txt` is written for this file; its length is `len(aln)` after loading it.

## Step 3: fit the trinucleotide model

```
ud quality fit-spscore --chrm $chr --window 60 --threshold 0.5
```

`--window` and `--threshold` only select the input file from step 2. The fit is the stage 4
non-cds fit (`fitting.trinuc_model_noncds`): `GT_CpG_ss` with every parameter independent
across edges, `omega` fixed at 1 and motif probabilities not optimised, so the result is
directly comparable with `intergenicAR/chrm<chr>/sm_output/trinucleotide_lh.pickle`. The
result is pickled to

```
intergenicAR/quality_aligned_chrm<chr>/sm_output/trinucleotide_lh_window<W>_qualitythreshold<T>.pickle
```

so fits with different settings sit side by side. As in stage 4, the pickle must be read in
the environment that wrote it.

## Step 4: ENS of every fit, and the comparison with the main pipeline

```
ud quality ens-spscore --window 60 --threshold 0.5
```

Runs once, not per chromosome. For chromosomes 1-22 and X it loads the step 3 pickle and,
with the helpers stage 5 uses (`ens.human_edge`, cogent3's
`expected_number_subs` at `t=1`), writes the Human-edge ENS to

```
results/tables/by_chromosome/trinuc_ENS_spscore_window<W>_qualitythreshold<T>.csv
```

with the stage 5 ENS columns (`Region` is `IGAR`, `Chromosome` is text) plus `window` and
`threshold`. `aln_length` is `len(result.alignment)` of the pickled result, since step 2
writes no `_alnstat.txt`. A missing pickle is an error (`--chrm` restricts the set); Y is
never included because no fragment of it keeps a window (see SLURM below). Stage 5 does not
read this table.

`notebooks/exploratory/ens_quality_aligned.ipynb` merges it with the `IGAR` rows of
`results/tables/by_chromosome/using_sps_quality/trinuc_ENS.csv` (the stage 4 fit of every window, same model), tabulates
the per-chromosome ratio of the two ENS values and of the two alignment lengths, and plots
the mean +/- SEM across chromosomes of both ENS values as two bars
(`results/figures/ens_igar_quality_vs_all_window<W>_qualitythreshold<T>.png`). The
notebook's first cell says what the comparison is: the model is identical, but the stage 3
filter (whole trinucleotides dropped around every `?` or gap in the raw frame) and the
step 1-2 filters (`?` columns dropped singly, all-gap columns removed, re-framed, windows
selected, then gapped trinucleotides dropped) keep different column sets, and the default
threshold essentially removes indel-dense windows, not mismatch-dense ones.

Result of the run of 2026-12-01 (intergenicAR re-extracted from the coordinates of
`ud intergenic-coords`), mean +/- SEM over chromosomes 1-22 and X: Human-edge ENS 0.020858 +/-
0.000301 for every window and 0.020511 +/- 0.000284 after the window filter; per chromosome the
filtered ENS is 0.9836 +/- 0.0009 of the unfiltered one, and the filtered alignment keeps 99.43%
+/- 0.10% of its length. On chromosome 22, 29.3% of the 107,617 intergenicAR windows and 16.7% of the
67,489 distalIG windows score below zero.

The exploratory notebooks in `notebooks/exploratory/` support the choice of settings:
`plotting_alignment_quality.ipynb` plots the per-window `sp_score` distribution of the
chromosome 22 step 1 files of intergenicAR and distalIG for one window size, `WINDOW` in its
second cell (60 columns, drawn to `results/figures/alignment_quality_spscore_60bp.png`). The
figures for 50 and 100 columns, and a 60-column subset, were drawn in October 2026 from the
earlier intergenicAR data and removed on 2026-12-01; set `WINDOW` and re-run the notebook to
draw another size. `app_alignment_quality.ipynb` checks
that `filter_windows_spscore` reproduces the clean-window subset selected there. The
defaults, 60 columns and 0.5, come from that chromosome 22 exploration.

## Step 5: constraint with the quality-aligned fit as the neutral reference

```
ud constraint --neutral quality [--window 60 --threshold 0.5]
```

Stage 5 for the trinucleotide model with one change: the neutral rate matrix comes from the step 3
fit and not from the stage 4 intergenicAR fit. For every class and chromosome it computes the ENS
under the class's own rate matrix (`selfQ` 1) and under the quality-aligned intergenicAR
matrix with the class's own motif frequencies (`selfQ` 0), and
`constraint = (ENS_selfQ0 - ENS_selfQ1) / ENS_selfQ0`. The step 4 table cannot be used for this:
it holds the ENS of intergenicAR under its own motif frequencies, which no constraint uses. The
quality-aligned alignment is fitted with the trinucleotide model only, so `--submodel singlent` is
refused (`docs/todo.md`).

It writes three tables to `results/tables/by_chromosome` (or `tables/by_chromosome` of `--results-dir`); `<tag>` is
`qualityneutral_window<W>_qualitythreshold<T>`. The main tables are not touched.

| Table | Layout |
| --- | --- |
| `trinuc_ENS_<tag>.csv` | as `trinuc_ENS.csv`; the `IGAR` rows repeat the step 4 table |
| `trinuc_constraint_<tag>.csv` | as `trinuc_constraint.csv`: chromosomes 1-22 and X, the constraint as computed |
| `trinuc_constraint_mean_sem_<tag>.csv` | as `trinuc_constraint_mean_sem.csv`: chromosomes 1-22, a negative constraint counted as 0 |

`ud uobs` multiplies the constraint table by the U_T of `ud mutability`
(`docs/by_chromosome/pipeline_constraint_estimates.md`); notebook 02 plots the mean/SEM table.

The command loads every fit pickle, so run it in a SLURM job, not on a login node:
`NEUTRAL=quality scripts/submit.sh scripts/slurm/by_chromosome/05_ens_constraint_tables.sh`.

Until 2026-12-08 this step was a stand-alone script, `scripts/uobs_quality_aligned.py`, which also
computed a U_obs with the earlier U_T tables. On 2026-12-08 (job 24997327) the command and the
script were run side by side: the three tables above came out byte for byte the same, and the
script was removed. Its fourth table, `Uobs_<tag>.csv`, is in `results/tables/by_chromosome/using_sps_quality/` and is
written by nothing any more.

Result of the script's run of 2026-12-01 (window 60, threshold 0.5; chromosomes 1-22 and X, the
constraint as computed, the earlier U_T tables; not the numbers of `ud uobs`). With the
stage 4 reference the script reproduced the three main tables byte for byte. With the
quality-aligned reference the neutral ENS of a class is on average 0.9836 of the stage 4
value (0.971 to 0.992 over classes and chromosomes), every constraint is lower, and total
U_d is 6.4426 against 7.1724 (-10.2%):

| Class | Constraint, stage 4 reference | Constraint, quality-aligned | Udregion, stage 4 reference | Udregion, quality-aligned |
| --- | --- | --- | --- | --- |
| cds | 0.6216 | 0.6152 | 0.7480 | 0.7404 |
| introns | 0.1879 | 0.1743 | 3.0838 | 2.8619 |
| intronsAR | 0.0972 | 0.0821 | 1.5938 | 1.3465 |
| utr3 | 0.3318 | 0.3206 | 0.2328 | 0.2250 |
| utr5 | 0.5601 | 0.5527 | 0.0969 | 0.0956 |
| proximal5IG | 0.3371 | 0.3260 | 0.2284 | 0.2209 |
| proximal3IG | 0.1928 | 0.1793 | 0.0912 | 0.0848 |
| distalIG | 0.0744 | 0.0588 | 1.0976 | 0.8674 |

## SLURM

One wrapper per step, submitted from the repo root in order, waiting for each array to finish
before the next. Chromosome Y keeps no window, so steps 2 and 3 run on tasks 1-23:

```
scripts/submit.sh scripts/slurm/by_chromosome/q1_masked_databank.sh
scripts/submit.sh scripts/slurm/by_chromosome/q2_filter_spscore.sh --array=1-23
scripts/submit.sh scripts/slurm/by_chromosome/q3_fit_spscore.sh --array=1-23
```

The wrappers hard-code `--window 60 --threshold 0.5`; edit `q2` and `q3` together when
changing them. Memory and time requested: 8 GB / 4 h, 4 GB / 4 h and 10 GB / 8 h. In the run of
2026-11-30 and 2026-12-01 the largest task peaked at 3.2 GB and took 6 min 46 s (step 1),
1.6 GB and 5 min 23 s (step 2), and 5.2 GB and 6 min 44 s (step 3). Step 3 prints optimiser
progress and one cogent3 warning per chromosome to the `.err` log (`using slow exponentiator
because 'eigen failed precision test'`); the fit completes. Logs go to
`logs/<job name>_<array job>_<task>.out|err`; the `NotCompleted` error described in
`docs/by_chromosome/pipeline_filtering.md` has the same meaning here (no fragment of the chromosome kept
any window).

## Side product: `masked-concat`

```
ud quality masked-concat --chrm $chr
```

Applies the step 1 filter to the same three regions but concatenates the fragments into
`<region>/chrm<chr>/singlent_nomasked.fa` with a `singlent_nomasked_alnstat.txt`. Nothing in
the pipeline or the notebooks reads it; it was used to inspect the gap content of whole
chromosomes in the archived chromosome 22 analysis. There is no SLURM wrapper for it.
