# Open items

Carried over from the 2026-09-24 audit of the script pipeline and the 2026-10-23 restructure review.
Items the restructure resolved are listed at the end so the history stays legible.

## Analysis decisions still open

### Two different definitions of "number of sites"
`*_ENS.csv` `aln_length` is the filtered alignment length (three species, ungapped, non-degenerate).
`mutability_motiflength3.csv` `numb_sites` and `length_perregion.csv` are the raw Human sequence
length from `ud human-seq`, with no gap/degenerate filtering and, for cds, no codon alignment or stop
trimming. `05_Ud_estimation.ipynb` multiplies a constraint estimated on the first set by a site count
from the second. Document the choice or unify.

### Mutation-rate means are unweighted across chromosomes
`04_summarystats_mutability.ipynb` normalises per row with site weights, then averages across
chromosomes with a plain mean, so small high-mutability chromosomes are over-weighted. Use a
site-weighted mean across chromosomes or say so.

### The quality-branch fit is only compared with intergenicAR itself
`ud quality ens-spscore` and `notebooks/exploratory/ens_quality_aligned.ipynb` (re-run 2026-12-01 on
the re-extracted intergenicAR) compare the ENS of the sp_score-filtered intergenicAR fit with the
stage 4 fit of the same region. The filter keeps 99.4% of the alignment and lowers the Human-edge
ENS by 1.6% on average (per-chromosome ratio 0.9836 +/- 0.0009, chr 1-22 + X). The
branch's motivation is the neutral reference every constraint is measured against, so the next
step is to recompute each region's constraint under the quality `Q_igar`
(`stages.constraint.region_ens` with the quality pickle). Also, the stage 3 and quality-branch
filters keep different column sets around masked runs and gaps, so a same-pipeline baseline
(`--threshold 0`) would separate the window selection from the filter difference.

### The "CpG" scale in both trinucleotide models is bound to omega
`models.py`: `ssym_preds = gn + cpg + omega` then `cpgdecay = ssym_preds[-1]`, which is omega.
`scales["CpG"]` is really "nonsynonymous". Stage 5 uses `expected_number_subs` and never reads the
scales, so current constraint values are unaffected; anything calling `get_scaled_lengths` gets
mislabelled quantities. Fix is `ssym_preds[-2]`, but it is a model change: decide before touching it.

### Chromosomes 7 and 19 lose the most sequence in the stage 3 filter
Noticed 2026-11-30 after re-filtering the four intergenic classes; not investigated. Share of the
Human sequence kept by `ud filter-noncds` (singlent filtered columns / `human_seq.fa` length, both
read from the `*_alnstat.txt` files in `<data root>/<region>/chrm<chr>/`): on chr7 it is 50%
(intergenicAR), 53% (proximal5IG), 56% (proximal3IG) and 58% (distalIG); on chr19 58-62%; on chrX
56% for intergenicAR. The class medians over chr 1-22 + X are 74-84%. utr5, utr3 and introns show
the same chr7 / chr19 pattern (introns: about two thirds kept on chr7 and chr19, 86% on chr1). A
first thing to check is whether one of the three species is absent from many alignment blocks on
those chromosomes, which would drop whole fragments at the renaming step.

### `human_seq.fa` is shorter than the visible Human sequence in the raw fragments
Noticed 2026-11-30; not reconciled. On chr22 the trial-extraction check of 2026-11-24 counted the
distinct Human positions on chr22 that are not masked (`?`) in the raw fragments, using every Human
record of every file: 7,613,009 (intergenicAR), 5,409,392 (distalIG), 412,272 (proximal5IG) and
353,964 (proximal3IG). `ud human-seq` wrote 6,866,634, 4,678,618, 394,724 and 334,934 for the same
chromosome (90%, 86%, 96% and 95%). A candidate cause is that fragments holding more than one Human
record (duplicated alignment blocks; 41 intergenicAR and 40 distalIG files in the trial) are dropped
when the species are renamed, but this was not checked file by file. It matters because
`length_perregion.csv` and the mutation supply are computed from `human_seq.fa` (see "Two different
definitions of number of sites" above).

### 0.17% of the aligned gene-region positions are missing from the `introns` extraction
Measured 2026-11-25; cause not established. The Human records of the `introns` fragments were
compared with the `align_blocks` table of the install. Of the 1,295,103,486 positions of the merged
protein-coding gene regions that lie inside an alignment block, 1,292,884,764 are in the fragments
and 2,218,722 (0.17%) are in no file: chr2 832,949; chr1 348,830; chr3 216,739; chr15 211,140; chr7
137,301; chr18 133,691; chr9 87,214; chr10 62,091; chr4 59,732; chr12 36,330; chr17 33,940; chrY
24,899; chr19 17,102; chr22 16,764; none on chr 5, 6, 8, 11, 13, 14, 16, 20, 21 and X. The same
comparison for `utr5` and `utr3` found no missing position. The error logs of the extraction are
empty and there are no `not_completed` records. Not known: which gene regions are affected, and
whether the missing positions are intron, exon or repeat. From reading `ensembl_tui` 0.7.9, `eti
alignments` can drop an alignment that fails to build or write without a message unless `--verbose`
is given; this was not tested. First things to do: list the missing positions per gene region and
alignment block, then build one affected region in Python to see the error.

### Fragments with more than one Human record are dropped (about 1% of the intron sequence)
Measured 2026-11-25. A fragment written by `eti alignments` holds several Human records when the
alignment block contains a duplicated segment: 567 of 27,484 `utr5` files, 454 of 20,224 `utr3`
files and 909 of 24,442 `introns` files. For `introns`, the unmasked intron positions counted over
every Human record are 627,282,455, and counted over single-Human files 620,216,852; the second
number equals the `human_seq.fa` length on each of the 24 chromosomes. So for `introns` the
difference (7,065,603 positions, 1.1%) is the sequence of the multi-Human fragments, which `ud
human-seq` does not keep; the renaming step of stage 3 drops them too (read from the source, not
measured). This supports the candidate cause given in the entry "`human_seq.fa` is shorter than the
visible Human sequence in the raw fragments" above for the intergenic classes, where it has not been
checked. Decide whether dropping these fragments is intended, and say so in the docs.

Related: `eti alignments` does not write the records of a file in a fixed order (in 0.7.9
`get_records_matching` collects them in a Python set; inferred from the source, and consistent with
two chr22 extractions of the same pieces giving different counts when only the first Human record of
each file is read). Nothing should rely on "the first Human record" of a fragment.

### Chromosome Y in the coordinate-defined classes
Noticed 2026-11-25; undecided. `ud filter-noncds --chrm Y` stops at the first class it is given with
`'NotCompleted' object has no attribute 'write'` (see `docs/pipeline_filtering.md`), so no class has
a filtered Y alignment or a Y fit; why every Y fragment is rejected was not checked. `ud constraint`
and the mutability notebooks use chr 1-22 + X, so nothing downstream reads Y, but `human_seq.fa` is
written for it (utr5 1,074; utr3 9,868; introns 355,604 positions). Little of Y is in the alignment:
35.9% of its known bases lie in an alignment block, and of the requested positions 4,179 of 11,017
(`utr5`), 40,577 of 58,288 (`utr3`) and 2,469,772 of 3,515,323 (gene regions) do; 35 of the 46 Y
`introns` files hold more than one Human record. Decide whether to leave Y out of `ud genic-coords`,
the download wrappers and the stage arrays (`--array=1-23`), or to keep it and document that it is
unused.

### intronsAR has slightly negative constraint on two chromosomes
Seen 2026-11-30 in `results/tables/trinuc_constraint.csv`: intronsAR on chr8 (-0.018) and chr16
(-0.0002). Notebook 05 clips negative constraint to zero only for the class totals, not per
chromosome, so the class mean includes these values. Decide whether that is intended.

### Visible Human positions in intergenicAR not explained by the repeat annotation
In the chr22 trial extraction of 2026-11-24, 23,681 visible (unmasked) Human positions of
intergenicAR (0.31%) were not explained by the repeat annotation. Accepted as it is on 2026-11-24;
not investigated further.

### Figure legends cover bars
In notebook 02's constraint bar chart the legend covers the top of the 5' UTR bar; in notebook 05's
proportions chart it overlaps the proximal 5' IG bars.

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

- **Leftovers.** `<data root>/trial_step4/` (chr22 trial of 2026-11-24, about 29 MB) and the job
  folders under `~/.claude-science-scratch/` can be deleted once nothing refers to them; one of those
  folders holds the only cluster copy of the old intergenic coordinate tables.
- **Stale figures.** `results/figures/alignment_quality_spscore_{50bp,100bp,60bp_subset}.png` come
  from earlier window settings and the old intergenicAR data; nothing re-draws them.

## Environment

- `eti install` with cogent3-h5seqs 0.9.1 (ensembl_tui pins 0.7.3) is unverified. If it fails, see
  the fallback in `docs/pipeline_downloaddata.md`.
- Whether `/opt/ohpc/pub/apps/micromamba` and `~/micromamba/envs/Udenv` are visible on compute nodes
  has not been checked with a job; the wrappers try `module load micromamba/2.0.2-2` first.

## Resolved by the restructure (2026-10-23)

- Repeat masking that failed at download for five regions: re-downloaded 2026-09-24; the download
  wrappers now print a mask report so it cannot go unnoticed again.
- Row accumulation across submodels and swapped alnstat names in stage 5: fixed in
  `stages/constraint.py`; covered by `tests/test_stages.py`.
- Mean/SEM CSV layout: stage 5 no longer writes mean/sem files; the notebooks do, and
  `05_Ud_estimation.ipynb` now filters both `*_mean_sem.csv` files to their mean rows.
- `-mutmotif` flag that was ignored: removed, along with the extractor's `motif_length` argument,
  which was never set and so never truncated anything. `ud human-seq` writes the full Human sequence.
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
