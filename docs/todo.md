# Open items

Carried over from the 2026-09-24 audit of the script pipeline and the 2026-10-23 restructure review.
Items the restructure resolved are listed at the end so the history stays legible.

## Analysis decisions still open

### The quality-aligned intergenicAR is no longer the neutral reference: code and tables to follow
Decided by the user on 2026-12-15. The constraint, and so U_obs, is to be measured against the
stage 4 intergenicAR fit (`ud constraint`, which is `--neutral main`), for both models. The help of
`ud constraint --neutral` gives the reason: the other regions are filtered with the gap flank and
the quality-aligned alignment is not.

Only the decision is recorded. On 2026-12-15 the code and the tables had not followed:

- `ud uobs` still reads the quality-neutral table (`uobs.NEUTRAL = "quality"`), and its help and
  its error message name `ud constraint --neutral quality`. It has to read the table of
  `ud constraint`.
- Done on 2026-12-15: notebook 02 reads the mean/SEM tables of `ud constraint` for both models
  (those of the gap flank, `*_constraint_mean_sem_gapflank_6bpomitted.csv`), and its text says so.
  Its outputs were cleared; run it once stage 5 has written the tables.
- Every committed table of `ud uobs` and `ud compare-sites`, and the U_obs of 6.32 and 4.98 quoted
  in the documents, are of the quality neutral. They are not the current estimate; there is none
  until `ud uobs` is changed and run again.
- `ud quality`, `ud constraint --neutral quality`, `NEUTRAL=quality` for
  `05_ens_constraint_tables.sh`, the three `trinuc_*_qualityneutral_window60_qualitythreshold0.5.csv`
  tables and `docs/pipeline_qualityaligned.md` are still there. The branch is left in place and
  not used (user's decision, 2026-12-15). It need not be run again for any result.
- The tests of `ud uobs` and the sentences of the other documents that describe what the code
  does follow when the code does. Each document carries a note of 2026-12-15 until then.

### U_T and U_obs under the gap-flank filter
Deferred by the user on 2026-12-15, when the gap-flank filter was added to stage 3
(`docs/pipeline_filtering.md`): only the constraint was to follow it. The whole-genome U_obs
followed on 2026-12-17 (6.95, the upper bound; "Left after `triplet_coords`" below). The lower
bound, U_T on the sites in the trinucleotide model, followed in code the same day (user's go-ahead
of 2026-12-17, after a plan and an adversarial review of it), and the run on chromosomes 1-22
after it (job 25077774): **the lower bound is U_obs 4.72**, with U_T 32.38 over 1,208,339,352
positions (`docs/pipeline_constraint_estimates.md` has both bounds per region).

Done on 2026-12-17, as designed with the user on 2026-12-15:

1. `ud triplets-sitesin-trinucmodel`, for the non-cds regions, reads what stage 3 writes for the
   gap flank: `trinucleotide_filtered_gapflank_<x>bpomitted.fa`, its alnstat file and
   `trinucleotide_filtered_stretches_gapflank_<x>bpomitted.csv`. It no longer opens the raw
   fragments of those regions. Before counting it checks that the stretches follow one another
   and are the whole file (and its alnstat length), that each is a whole number of trinucleotides,
   and that the Human bases of every stretch are the reference genome at its coordinates,
   reverse-complemented for a record of strand -1. A stretch without coordinates stops the
   chromosome. The cutting of UTR stretches by the strand of their gene and the count of positions
   held twice are as before; cds is as before.
2. `--gap-flank` on `ud triplets-sitesin-trinucmodel` and, for these sites only, on
   `ud mutability`; the label is on the count folder
   (`human_triplets_sitesin_trinucmodel_gapflank_6bpomitted/`) and on the five U_T tables. The
   flank is part of the sites (`mutability.sites_of("sitesin_trinucmodel", flank)`).
   `ud uobs --sites sitesin_trinucmodel` reads the U_T of the flank of its constraint.
3. `intergenic_RNA` is counted: nine regions, the constant taken over them, intergenicAR still
   not counted (user's decision, 2026-12-17; it extends decision 17 of
   `docs/human_seqtodo_plan.md`, which said the eight regions).
4. The count table has an `aln_length` column, the columns of the alignment each row was counted
   on, and `ud mutability` refuses a table where it is not the alnstat length in the store.
5. The tests of `tests/triplet_coords/test_triplets_sitesin_trinucmodel.py` run stage 3 for their
   filtered files and work out the gap flank a second way.
6. The `_sitesin_trinucmodel` copies of notebooks 04 and 05 read the gap-flank tables
   (`FLANK = GAP_FLANK`); they were run once the tables existed.

The user's decisions of 2026-12-17, besides the constant: the earlier non-cds path (blocks found
in the raw fragments, the filter without a flank) is removed, so the eight-region tables of
2026-12-08 cannot be counted again; a stretch without coordinates stops the chromosome; the window
of three bases stays inside each stretch (the neighbouring genome base is not used).

The trial, chromosomes 21 and 22 (2026-12-17, in the session; 39 s and 65 s, 0.8 GB): both tables
were written. Checked with a script apart from the stage:

- the cds row of each is the row of the table of 2026-12-08;
- for every non-cds region the 64 counts are those read off the genome at the stretch coordinates
  (plus strand; utr5 and utr3 in the direction of the gene, taken from the whole-genome blocks),
  and the length is the alnstat length;
- the alignment inside every trinuc fit pickle of stage 4 (the nine non-cds ones and cds) is the
  file counted, in the three species.

No non-cds region holds a position twice on those chromosomes; cds holds 246 on chromosome 22.

The run, chromosomes 1-22 (2026-12-17, with the user's go-ahead for each step):

1. `03d_triplets_sitesin_trinucmodel.sh`, job 25077774: the 22 tasks completed (40 s to
   12 min 12 s, 1.4 GB at most; the tables of the trial were written again). The command made the
   genome check on every chromosome.
2. `ud mutability --sites sitesin_trinucmodel`, `ud uobs --sites sitesin_trinucmodel` and
   `ud compare-sites` in the session, then the two notebook copies: the nine tables
   `*_sitesin_trinucmodel_gapflank_6bpomitted.csv` and the two figures.
3. Checked on the 22 count tables: the cds rows are the rows of 2026-12-08 on every chromosome;
   each region's `aln_length` adds up to the columns of its alignments (1,208,344,953 in all) and
   the counted length is 1,208,339,352, less the 5,601 bases of the six genes of decision 19; no
   non-cds region holds a position twice on any chromosome.
4. U_obs 4.72 is beside 6.95 in `CLAUDE.md`, `docs/pipeline_constraint_estimates.md` and
   `docs/pipeline_summary.md`.

Not done: the comparison of the alignment inside each fit pickle with the file counted, on the
20 chromosomes other than 21 and 22.

To keep in mind when the bounds are quoted (found by the review of 2026-12-17):

- The intronsAR alignment holds the focal repeats inside exons, which across the whole genome are
  `other` or `cds`: on chromosomes 19, 21 and 22, 0.9% to 3.3% of its bases. For that region the
  lower bound is not counted on a subset of the upper one, and `numb_sites_ratio` of
  `ud compare-sites` is too high by that much. Whether the bases in annotated cds are also in the
  cds alignment has not been looked at.
- 2.5% to 4.2% of the positions have no trinucleotide window of their own (the two ends of every
  stretch; mean stretch 47 to 72 bases).
- The command checks the Human row of a non-cds alignment only. That the fit was made from the
  file counted was checked by hand on chromosomes 21 and 22, not on the others.
- The statements about positions held twice in intronsAR (decision 13 and decision 21 of
  `docs/human_seqtodo_plan.md`, and "intronsAR counts the positions of overlapping genes more than
  once" below) are of the per-gene extraction and of the tables of 2026-12-08.

### Remove chromosome X from the estimates
Note of 2026-12-08, at the user's request: X should be taken out of the estimates.

Done on 2026-12-08 for everything that reaches a figure or U_obs: the mutation rates, region
lengths and U_T (`ud mutability`, chromosomes 1-22), U_obs (`ud uobs`), and the mean and SEM of the
constraint (`ud constraint`, through `constraint.used_constraint`). Notebooks 02, 04 and 05 plot
those tables.

Still holding X: the per-chromosome tables `*_ENS.csv` and `*_constraint.csv` of `ud constraint`
and the table of `ud quality ens-spscore` (`regions.CHROMOSOMES_NO_Y`), where X is a row nothing
downstream averages; the figures quoted in `docs/pipeline_qualityaligned.md` and
`docs/pipeline_summary.md`, which are of earlier runs; and the five earlier tables listed in
`docs/pipeline_constraint_estimates.md`. Decide whether X should leave the per-chromosome tables too.

### The single-nucleotide model has no quality-aligned neutral reference
Overtaken on 2026-12-15: the quality-aligned reference is no longer used (first entry of this
section), so both series are measured against the stage 4 fit and differ in the model only
(notebook 02, since 2026-12-15). None of the choices below is needed. Kept for the record:

Noted 2026-12-08, at the user's request, when the constraint of the figures was made the same as
the constraint of U_obs (chromosomes 1-22, a negative constraint set to 0, quality-aligned
intergenicAR as the neutral reference for the trinucleotide model). The quality-aligned intergenicAR alignment
(`ud quality filter-spscore`) is fitted with the trinucleotide model only (`ud quality fit-spscore`,
`GT_CpG_ss`), so `ud constraint --neutral quality` exists for `--submodel trinuc` alone. The
single-nucleotide bars of the constraint figure (notebook 02) are therefore still measured against
the stage 4 intergenicAR fit, while the trinucleotide bars beside them use the quality-aligned one:
the two series differ in the model and in the neutral reference.

Choices, none taken yet. Until one is, the figure is as in the first choice, with the difference
stated in the text of notebook 02 and not in the figure:

- Keep the single-nucleotide bars against the stage 4 fit and say so in the figure. No new fit.
- Fit the single-nucleotide model to the quality-aligned alignment: a submodel option for
  `ud quality fit-spscore` (the alignment is filtered in whole trinucleotides, which a
  single-nucleotide model reads without change), a 23-task array job, and `--neutral quality` for
  `--submodel singlent` in `ud constraint`. The two series then differ in the model only.
- Drop the single-nucleotide bars from the figure.

### Two different definitions of "number of sites"
`*_ENS.csv` `aln_length` is the filtered alignment length (three species, ungapped, non-degenerate).
`mutability_motiflength3.csv` `numb_sites` and `length_perregion.csv` are the raw Human sequence
length from `ud human-seq`, with no gap/degenerate filtering and, for cds, no codon alignment or stop
trimming. U_obs multiplies a constraint estimated on the first set by a site count from another:
in the earlier method the one above, and in `ud uobs` (U_T across the whole genome, `--sites
wholegenome`) the length `ud human-triplets` counts on the Human genome. There the gap is wider than
in the earlier method: 1.836 Gb counted for the eight regions on chromosomes 1-22 against 1.428 Gb
in the filtered alignments (77.7%).

Revised 2026-12-08: the gap does not arise in U_T on the sites in the trinucleotide model
(`ud uobs --sites sitesin_trinucmodel`, `docs/human_seqtodo_plan.md`, chunk 6). Its site count is the
filtered alignment itself: `ud triplets-sitesin-trinucmodel` stops unless the positions it counts are
`trinucleotide_filtered.fa`, column for column. The only difference left is in cds: the genes whose
Human coding length is not a multiple of three are in the constraint data and not in the count
(6 genes, 5,601 bases).

Decided by the user on 2026-12-08: both are reported, as bounds. U_T across the whole genome is the
upper bound (every annotated position is given the constraint measured on the filtered ones) and U_T
on the sites in the trinucleotide model the lower bound (only the positions the constraint was
measured on are counted). What stays open is whether a single value between them is wanted.

### Mutation-rate means are unweighted across chromosomes
`ud mutability` (`mutrate_mean_sem`; until 2026-12-08 the code of
`04_summarystats_mutability.ipynb`) normalises per row with site weights, then averages across
chromosomes with a plain mean, so small high-mutability chromosomes are over-weighted. Use a
site-weighted mean across chromosomes or say so.

### The quality-branch fit is only compared with intergenicAR itself
Since 2026-12-15 the branch is the neutral reference of nothing (first entry of this section);
this matters only if the branch is taken up again.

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
(-0.0002); against the quality-aligned intergenicAR, -0.034 and -0.018. Decided 2026-12-08: a
negative constraint counts as 0, per region and chromosome, in the mean and SEM of the constraint
and in U_obs alike (`constraint.used_constraint`). The constraint tables keep the values as
computed. Why the two are negative is not explained.

### intronsAR counts the positions of overlapping genes more than once
Measured 2026-12-07 on the raw fragments. `scripts/download/intronsAR.sh` runs `eti alignments
--coord_names <chr>`, which extracts every protein-coding gene span on its own, without merging
overlapping genes (one file per gene, `ENSG....fa`). A position that lies in two genes is therefore
written into two files. Placing every unmasked (not `?`) Human base of the raw files on the genome by
its record name (`homo_sapiens:<chr>:<start>-<stop>:<strand>`):

| Chromosome | Unmasked Human bases in the files | Distinct positions | Positions in more than one file | Extra |
| --- | --- | --- | --- | --- |
| 21 | 6,351,461 | 5,769,544 | 556,446 | 581,917 (10.1%) |
| 22 | 9,192,814 | 8,521,631 | 645,363 | 671,183 (7.9%) |

The counts are over every Human record of every file. `ud human-seq` and stage 3 drop files with more
than one Human record (entry above), so the share in `human_seq.fa` and in the filtered alignment may
be somewhat lower; not measured. Other chromosomes not measured.

Consequences: the intronsAR length in `length_perregion.csv` and its U_T are inflated by up to about
8-10%, and the intronsAR constraint gives extra weight to the positions of overlapping genes. The
classes defined by coordinate tables do not have this problem: `genic_coords.build_partition` merges
the genes before writing the tables, so `introns`, `utr5`, `utr3` and the intergenic classes hold each
position once. For comparison, cds (one `eti homologs` file per gene) counts 6,692 bases twice
(0.02%; 32,311,773 bases summed over the 18,345 genes with a file, 32,305,081 distinct).

In the filtered trinucleotide alignment (what the constraint is fitted on), measured 2026-12-08 by
`ud triplets-sitesin-trinucmodel`, which places every block of the filtered alignment on the genome:

| Chromosome | Region | Bases in the filtered alignment | Distinct positions | Positions in more than one block | Extra |
| --- | --- | --- | --- | --- | --- |
| 21 | intronsAR | 4,250,094 | 3,978,845 | 251,261 | 271,249 (6.8%) |
| 22 | intronsAR | 6,063,825 | 5,762,899 | 294,375 | 300,926 (5.2%) |
| 22 | cds | 536,265 | 536,019 | 246 | 246 (0.05%) |

Over chromosomes 1-22 (job 25000224): intronsAR 422,880,066 bases, 401,295,292 distinct positions,
21,584,774 bases counted again (5.4%; between 1.9% on chromosome 18 and 12.1% on chromosome 19);
cds 688 bases counted again; the six regions defined by coordinate tables, none.

Extra is over the distinct positions. cds on chromosome 21 and the six regions defined by coordinate
tables, on both chromosomes, hold no position twice. So the share is lower in the filtered alignment
than in the raw files, as expected, and the problem is confined to intronsAR and, barely, cds. The
stage prints the same line for every region and chromosome it runs
(`logs/triplets_sitesin_trinucmodel_*.out`).

U_T across the whole genome (`docs/human_seqtodo_plan.md`, chunks 1-5) counts each position once, so
it removes this from U_T but not from the constraint. U_T on the sites in the trinucleotide model
(chunk 6) counts these positions as often as the constraint data holds them (decision 13). Decide whether to re-extract intronsAR from a merged coordinate
table (for example the focal repeats inside `genic_coordinates/chrom<chr>_genes_merged.tsv`).

### `--mask_shadow` leaves a record with no focal repeat entirely unmasked
Settled in the raw folders on 2026-12-14: intronsAR and intergenicAR were extracted again with
`--mask_shadow focalAR_1column.txt --strict_masking`, and on chromosome 22 no record of the three
species is left entirely unmasked unless it lies entirely in a focal repeat (closed entry "RNA
genes masked in the three intergenic regions", at the end). The filtered alignments, fits and tables still hold these records until stages 3 to 5 and the
quality branch are run again. The filtered files of intronsAR are dated 2026-10-26 (chromosomes 1
and 22 looked at), before its extraction of 2026-12-09 too. What follows is the entry as written.

Found 2026-12-07 with `scripts/check_blocks_against_fragments.py` (chunk 2 of
`docs/human_seqtodo_plan.md`). intronsAR and intergenicAR are extracted with `eti alignments
--mask_shadow focalAR_1column.txt`, which should mask everything except the focal repeats. A record
that contains no focal repeat should therefore come out entirely masked. It comes out entirely
unmasked: `cogent3` `Sequence.with_masked_annotations` returns the sequence unchanged when it finds
no feature (`if not annotations: return self`), also with `shadow=True`. All 199 Human records without
a focal repeat on chromosomes 21 and 22 are unmasked from end to end.

Unmasked Human bases that are not in a focal repeat, all of them in such records:

| | intronsAR chr 21 | intronsAR chr 22 | intergenicAR chr 21 | intergenicAR chr 22 |
| --- | --- | --- | --- | --- |
| Human records without a focal repeat | 77 | 67 | 9 | 46 |
| Their bases, all fragments | 87,101 | 166,066 | 4,538 | 23,861 |
| Their bases, fragments with one Human record | 85,308 | 148,438 | 4,538 | 23,678 |
| Share of `human_seq.fa` | 1.38% | 1.63% | 0.05% | 0.34% |

In intergenicAR, the neutral reference, this sequence is mostly proximal intergenic. In intronsAR it
is coding, UTR and intron sequence (30,639 coding bases on chromosome 21, all fragments).

An earlier entry here recorded 23,681 visible Human positions (0.31%) that the repeat annotation did
not explain in the chr22 trial extraction of 2026-11-24, accepted and not investigated. The 23,678
found now on the same chromosome are very probably the same positions; the trial extraction itself
was not re-examined.

Not measured: the other chromosomes, how much of this sequence passes the stage 3 filter into the
fitted alignments, and the Chimpanzee and Orangutan records, which are masked from their own
annotation and must behave the same way.

The genome-based U_T of the plan is not affected: its intronsAR and intergenicAR blocks hold focal
repeats only (decision of 2026-12-07 to keep them so). The constraint is affected. Decide whether to
remove these records before filtering. A record cannot be recognised by the absence of `?` alone,
because a record that lies entirely inside a focal repeat has none either; the focal repeat positions
of `triplet_coords.load_repeats` tell the two apart.

### After the RNA-masked extraction: stages 3 to 5, the intergenic RNA class and U_T
The extraction itself is closed (2026-12-15; "RNA genes masked in the three intergenic regions" at
the end of this file has the plan, the decisions, the trial and the results). Since 2026-12-15 the
raw folders of distalIG, proximal5IG and proximal3IG have the RNA genes masked and those of
intergenicAR and intronsAR are extracted with `--strict_masking`. Stages 3, 4 and 5, `human-seq`
and the quality branch have not been run on them (user's decision of 2026-12-14: the plan ended at
the extraction), so every filtered alignment, fit and table is still of the earlier extractions.

To settle before stages 3 to 5 are run on the new extraction (review of 2026-12-14):

- Settled on 2026-12-15: the quality-neutral table is no longer used (user's decision, first
  entry of "Analysis decisions still open"), so the quality branch is not run again and the
  neutral reference is the stage 4 fit of the new intergenicAR extraction. Until the code follows,
  `ud uobs` and the trinucleotide bars of the constraint figure still read the quality-neutral
  table, whose fits are in `intergenicAR/quality_aligned_chrm<chr>/` and were made from the
  intergenicAR extraction without `--strict_masking`; replacing the raw folder did not touch them.
- The three intergenic regions will no longer hold lncRNA genes, while intergenicAR, the neutral
  reference, still does (47.6% of it lies in lncRNA gene spans, Human genome), and so do introns
  and intronsAR (13.0% and 12.6%). Whether
  the substitution rate differs inside and outside lncRNA genes has not been measured; if it
  does, the constraint moves for a reason that is not selection.
- `REPLACE_EXISTING=1` deletes a raw folder before it writes. A chromosome whose extraction fails
  is left with no raw data, and `/xdisk` is not backed up.
- Not measured: how much of the filtered alignments of the three regions lies in lncRNA genes (the
  figures of the closed entry are of the Human genome, before alignment and filtering), and what
  the new calls remove on the chromosomes other than 22.

An intergenic RNA class of its own (user's decisions of 2026-12-14, taken after the RNA-masking plan):

- Done on 2026-12-14: `ud rna-coords` (`src/estimating_ud/rna_coords.py`, tests in
  `tests/rna_coords/`) and `scripts/download/intergenic_RNA.sh`. Since 2026-12-16 the class is in
  `regions.REGIONS` for its constraint (stages 3 to 5); no U_T sees it (the plan below).
- The class is every transcript, introns and exons, of the genes of the ten biotypes, outside the
  merged protein-coding gene spans, without the exons of pseudogenes, TEC and IG/TR genes, extracted
  with `--mask allAR_1column.txt` and no `--mask_ref`. Chromosomes 1-22: 700,716,445 bp in 32,061
  rows, of which 314,617,780 bp lie outside the Human repeats; 28,632,561 bp of those are RNA exon
  and the other 91% intron (`docs/pipeline_downloaddata.md`, "Intergenic RNA"). The first version,
  of the same day, took the exons only (47,832,685 bp in 112,497 rows); the user changed it to
  whole transcripts.
- An intronic RNA class was planned with it and dropped by the user. The RNA genes inside
  protein-coding gene spans stay in `introns`, which is no longer part of the RNA-masking plan
  (their exons: 13.6 Mb, 8.6 Mb of it outside the repeats, 1.12 Mb on exons of non-canonical
  protein-coding transcripts).
- Done on 2026-12-14: `ud rna-coords` wrote the 24 tables to `rna_coordinates/` (total line:
  735,647,384 bp in 33,810 rows, as counted beforehand).
- Done on 2026-12-14: the chromosome 22 trial of the wrapper (job 25047873: 32 min 25 s, 6.9 GB at
  the peak, 748 fragments, 54.5% of the Human bases masked, no `not_completed` record).
- Done on 2026-12-15: the other 23 chromosomes (job 25049221, `--array=1-21,23-24%5`), read the
  same day. 23 of 23 tasks completed, no `not_completed` record, longest task 4 h 42 min
  (chromosome 2), 9.6 GB at the peak (chromosome 1). Counted over every fragment, 55.0% of the
  Human bases are masked on chromosomes 1-22 (394,446,085 of 717,603,635; the annotation predicts
  55.1%), 64.2% on X and 56.8% on Y. The class is 34,117 fragments in 5.1 GB.
- Seen in that count and not looked into: chromosome 9 holds 30% more Human sequence than its
  table (3,074 Human records in 1,688 fragments) and chromosome 16 has 2,515 records in 1,497
  fragments, so many blocks carry several Human records; chromosome Y holds half of its table
  (196 fragments from 638 rows), chromosomes 19 and 20 hold 89% and 94%
  (`docs/pipeline_downloaddata.md`, "Intergenic RNA").
- The mask report of `scripts/download/_env.sh` does not print a share: it divides the masked bases
  by the other characters of the Human rows, gaps included, over the first 200 fragments (44.9% for
  this class on chromosome 22, where the share is 54.5%). The 17% and 22% quoted for utr5 and utr3
  come from the same division. Not changed; to decide.
- Decided on 2026-12-15 (user): the class becomes a region. It gets a constraint, enters U_obs as
  a ninth region, and is fitted with both models. Planned below, not implemented.
- This class takes the whole RNA genes, which is what the extraction of 2026-12-14 masks in the
  three intergenic regions. Those were extracted again on 2026-12-14 and 15, so their raw folders share no Human
  position with it, and only the 4.4 Mb of pseudogene, TEC and IG/TR exon inside RNA genes is in
  no class (its focal repeats stay in intergenicAR). Their filtered alignments and fits are still
  of the earlier extraction and hold all of this class, until stages 3 and 4 are run again.
- The class is mostly lncRNA intron, so its constraint is not that of RNA exon. An exon-only
  constraint would need the exon table again.
- Not measured: how much of the class passes the stage 3 filter, and how much the chimpanzee and
  orangutan repeats mask beyond the Human ones.

Plan to make `intergenic_RNA` a region (drawn up 2026-12-15 from the code of that day; the user's
decisions: it enters U_obs, both models, measured against the stage 4 intergenicAR fit like every
other region). Each run on the cluster is to be approved.

Status, 2026-12-16 (user's decisions of that day: the constraint only, no U_T; the six constraint
tables and the figure of notebook 02 are replaced by ones that hold the class):

- Step 1 is done, in another way than written below. The class is in `REGIONS`, `NONCDS_REGIONS`
  and `COORDINATE_NAMED_REGIONS`, so in `CONSTRAINT_REGIONS`. It is **not** in `REGION_LABELS`:
  `FIGURE_REGIONS`, `ud mutability`, `ud uobs` and notebooks 04 and 05 take their regions from that
  list and would ask for a U_T nothing has counted. `CONSTRAINT_REGION_LABELS` (the eight and
  "Intergenic RNA" after "Distal IG") is what notebook 02 draws. Since 2026-12-17 the whole-genome
  U_T takes its regions from that second list and the U_T on the sites in the trinucleotide model
  from `REGION_LABELS` (`mutability.Sites.ut_regions`); the two lists become one only when the
  second method counts the class too.
- `ud filter-noncds` prints, per region, how many fragments the renaming step leaves out and why
  (several records of a species, or none), with the unmasked Human bases they hold. That is the
  count the last point of "Not checked" asks for.
- Stage 3 was run on the class on 2026-12-16 (job 25069135): chromosomes 1-22 and X, both models.
  The task of chromosome Y fails, since no fragment of it is kept. On chromosomes 1-22 the
  alignments hold 210,545,411 columns (singlent) and 206,351,046 (trinuc). 7,828 of the 32,673
  fragments were skipped: 5,889 where a species has no record (28,012,476 unmasked Human bases)
  and 1,939 where every species has one and one has several (16,999,807). Chromosome 7 keeps 844
  of 2,115 fragments, chromosome 9 1,041 of 1,688, chromosome 16 806 of 1,497.
- Stage 4 was run on the class on 2026-12-16 (job 25070106, chromosomes 1-22 and X, both models;
  46 fits, 22 GB; the longest task 5 min 28 s and 7.0 GB at the peak), and stage 5 after it (job
  25070499, 3 min 28 s). The six tables of `ud constraint` hold nine regions since then: 207 rows
  in each constraint table, 437 in each ENS table. The rows of the eight earlier regions are the
  ones of job 25068734, character for character. Constraint of the class, mean and SEM over
  chromosomes 1-22: 0.110 ± 0.005 (singlent) and 0.100 ± 0.004 (trinuc); from 0.063 (chromosome
  22) to 0.142 (chromosome 6) in singlent, 0.173 on X; no chromosome is negative.
- Notebook 02 was run on the nine-region tables on 2026-12-16: its outputs and
  `constraint_by_region_gapflank_6bpomitted.png` show nine regions, "Intergenic RNA" last. The
  plan is finished as far as the constraint goes; what is left is U_T (steps 5 to 7 below).
  `logs/constraint_tables_8regions/` (gitignored) holds the six tables as job 25068734 wrote them,
  with eight regions; it can be deleted.
- What had to be in place first is in place for the constraint: stages 3 and 4 were run on the raw
  folders of 2026-12-14 with the gap flank (jobs 25060645 and 25068238), so the three intergenic
  regions no longer hold the class.

Stages 3, 4 and 5 take their regions from the lists of `regions.py` and have no rule of their own
per region, so the constraint needs little code. U_T needs more. Of it, `triplet_coords` follows
the extraction since 2026-12-16 (step 5); the count tables and every U_T table do not ("Left after
`triplet_coords`" below).

What has to be in place first; none of it is part of the plan:

- Stages 3 and 4 on the raw folders of 2026-12-14 for distalIG, proximal5IG, proximal3IG,
  intergenicAR and intronsAR, with the gap flank (`regions.GAP_FLANK`). On 2026-12-15 the data
  store held no `*_gapflank_6bpomitted` file: the filtered alignments and fits were of
  2026-11-30 and earlier, and those of the three intergenic regions hold every position of this
  class. Adding the class before they are redone counts its positions twice.
- `ud uobs` and notebook 02 read the tables of `ud constraint`, not the quality-neutral ones
  (first entry of "Analysis decisions still open").
- `ud triplets-sitesin-trinucmodel` reads the gap-flank files. On 2026-12-15 it still read the
  files of the filter used before (`regions.py`, module docstring), so the lower bound of U_T
  cannot take the class before that.

The steps:

1. `regions.py`: `intergenic_RNA` in `REGIONS`, `NONCDS_REGIONS` and `COORDINATE_NAMED_REGIONS`
   (its fragments are named by coordinates), and in `REGION_LABELS` as "Intergenic RNA" after
   "Distal IG". `CONSTRAINT_REGIONS` and `FIGURE_REGIONS` follow from those. The tests that pin
   nine regions and eight figure regions change with it.
2. Chromosome 22 trial of stage 3 and stage 4 on the class alone (`REGIONS="intergenic_RNA"` with
   wrappers 03 and 04), both models: how much of the class passes the filter, and the time and
   memory of the fits.
3. The arrays for the class: stage 3 on 1-24, stage 4 on 1-23 if Y gives no filtered alignment,
   as in the other classes defined by coordinates; both models.
4. Stage 5, `ud constraint` (`05_ens_constraint_tables.sh`): the class is in its tables through
   `CONSTRAINT_REGIONS`.
5. U_T across the whole genome, `triplet_coords.py`: the three intergenic regions built with the
   RNA gene spans removed, as `RNA_allAR_1column.txt` extracts them (`load_repeats` refuses a
   list of theirs that names a gene biotype, so `GENE_NAMES` and `MASK_LIST` change), and
   `intergenic_RNA` as an eleventh region, the table of `rna_coords` minus the repeats of
   `allAR_1column.txt`. `other` then takes only the exons removed from the class (4.4 Mb before
   the repeats) instead of the whole class. Done on 2026-12-16, the code and its tests only
   (`RnaMask`, `load_rna`, `gene_span_intervals`; `intergenic_RNA` is read on the plus strand,
   user's decision). Not done: `ud human-triplets` (array 1-23) and
   `ud mutability` again.
6. U_T on the sites in the trinucleotide model: the class in
   `blocks_sitesin_trinucmodel.REGIONS`, then `ud triplets-sitesin-trinucmodel` and
   `ud mutability --sites sitesin_trinucmodel` again.
7. `ud uobs` for both U_T, `ud compare-sites`, and notebooks 02, 04 and 05 with their two copies
   run again.
8. The documents and the wording in the code ("eight regions" in `uobs.py`, "ten regions" in
   `mutability.py`, the README and `CLAUDE.md`), and the whole test suite.

Not checked when the plan was written:

- whether the notebooks fix colours or positions for eight bars;
- whether the code of the sites in the trinucleotide model needs more than the entry in its list
  for a region that is neither cds nor UTR;
- whether chromosome Y gives a filtered alignment for the class;
- how much the class loses because stage 3 drops a fragment with several Human records. Chromosome
  9 has 3,074 Human records in 1,688 fragments, and the trial of step 2 is on chromosome 22, so
  the loss is to be counted per chromosome after step 3.

Deferred, U_T (user's decision of 2026-12-14: the constraint first):

- Done on 2026-12-16: `triplet_coords` builds the three intergenic regions with
  `RNA_allAR_1column.txt` and `intergenic_RNA` as an eleventh region. The tables in
  `human_triplets/` and the `wholegenome` U_T are of the rule before and keep counting the RNA
  genes as intergenic until the recount ("Left after `triplet_coords`" below).
- The masked positions need a region. Under the present rules they would fall into `other`, which
  has no constraint: `other` grows from 161 Mb to about 480 Mb (318.6 Mb from the intergenic
  regions) and the upper-bound U_obs falls for that reason alone. An RNA
  region of its own is the alternative, and the one chosen on 2026-12-15 (step 5 of the plan
  above).
- `ud triplets-sitesin-trinucmodel` has to be run again after the five regions are filtered again
  (it checks its blocks against `trinucleotide_filtered.fa`), and it reads the raw fragments.
- Until U_T is redone, `ud uobs` would multiply the new constraint by a U_T of the old definition.
- Replacing the raw folders removes the fragments the committed constraint and U_T tables were
  made from; they can only be had again by extracting with the old lists and without
  `--strict_masking`.
- `triplet_coords` uses the Human annotation only, while the extraction masks from the annotation
  of the three species; that difference is older than this plan.

### Left after `triplet_coords` (2026-12-16)
`triplet_coords.py` and its tests follow the extraction of 2026-12-14 (user's decision of
2026-12-16: only that module now, the rest of the U_T calculation later). Checked on that day,
nothing written to the data store: on chromosomes 21 and 22 the blocks of cds, utr5, utr3, introns,
intronsAR and intergenicAR are those of the committed module, and the five other regions cover the
positions the four covered; chromosomes 1-22 give 314,617,780 bp of `intergenic_RNA` before `N` is
cut (the number of `docs/pipeline_downloaddata.md`); on chromosome 22, 3,701,165 bp leave the
three intergenic regions, 3,585,181 to `intergenic_RNA` and 115,984 to `other`.

Done on 2026-12-17:

- The recount: `03c_human_triplets.sh` on chromosomes 1-22 and X (job 25076786, 23 tasks, the
  longest 48 s and 2.5 GB). `human_triplets/chrm<chr>.csv` hold the eleven regions; the ten-region
  tables of 2026-12-07 are overwritten. On every one of chromosomes 1-22 the lengths and window
  counts of cds, utr5, utr3, introns, intronsAR and intergenicAR are those of the committed
  mutability table, and the total length is the same. Chromosomes 1-22: proximal5IG 20,556,262 ->
  11,817,276, proximal3IG 17,185,205 -> 12,389,447, distalIG 587,109,623 -> 282,135,470,
  `intergenic_RNA` 314,417,776, `other` 153,857,430 -> 157,948,551.
- `intergenic_RNA` gets a U_T row across the whole genome (user's request). The regions that get a
  U_T are said per set of sites (`mutability.Sites.ut_regions`): the nine of
  `regions.CONSTRAINT_REGION_LABELS` for `wholegenome`, the eight of `regions.FIGURE_REGIONS` for
  `sitesin_trinucmodel`, whose tables come out byte for byte as with the code before. `ud uobs`
  takes the same list and refuses a constraint table of other regions; the count-table refusal of
  `ud mutability` now says which regions the table holds and which command to run again.
- Run in a scratch folder, nothing written to `results/tables/`: U_T 49.19 over the nine regions
  (49.32 over the eight of 2026-12-08); `intergenic_RNA` 8.14 (16.5% of it), distalIG 7.21 (was
  15.05), proximal5IG 0.39 (was 0.68), proximal3IG 0.34 (was 0.48); cds, introns, intronsAR, utr3
  and utr5 higher by 4 parts in a million (the constant: 2.553423e-8, was 2.553412e-8).

- `ud uobs` reads the constraint of `ud constraint` under the gap flank,
  `trinuc_constraint_gapflank_<x>bpomitted.csv`, and no longer the quality-neutral table (user's
  decision). It and `ud compare-sites` take `--gap-flank`; the tables written carry the flank at
  the end of their name. `ud mutability` and `ud uobs` were run into `results/tables/`: five
  `_UTwholegenome` tables (nine regions) and three `Uobs_*_UTwholegenome_gapflank_6bpomitted.csv`.
  **U_obs 6.95**, the upper bound: introns 2.91, intronsAR 1.59, `intergenic_RNA` 0.85, cds 0.75,
  distalIG 0.34, utr3 0.23, proximal5IG 0.12, utr5 0.10, proximal3IG 0.06. 69.6% of it is in the
  genic non-coding regions. One negative constraint is used as 0 (distalIG, chromosome 22).
- Notebooks 04 and 05 and their two copies take their regions from
  `mutability.region_labels(SITES)`; notebook 05 has `FLANK` and writes
  `proportions_by_region_UTwholegenome_gapflank_6bpomitted.png` and
  `mutrate_by_region_UTwholegenome_gapflank_6bpomitted.png`. All four were run.

Left, in the order it has to happen:

- The lower bound. Since 2026-12-17 `ud triplets-sitesin-trinucmodel` reads the gap-flank files
  and counts the class, and `ud uobs --sites sitesin_trinucmodel` no longer refuses. Done on
  2026-12-17 on chromosomes 1-22: U_obs 4.72, the lower bound of 6.95 ("U_T and U_obs under the
  gap-flank filter" above). 4.98 is of the quality-neutral constraint and the earlier filter and
  is not to be quoted beside 6.95.
- The tables and figures nothing writes any more: `Uobs_*_UTwholegenome.csv` and
  `Uobs_*_sitesin_trinucmodel.csv` without a gap-flank label, `UT_methods_comparison_sitesin_trinucmodel.csv`,
  `proportions_by_region_UTwholegenome.png`, `mutrate_by_region_UTwholegenome.png`. To delete or
  keep: the user's decision. The copy of notebook 05 still shows the three `_sitesin_trinucmodel` ones.
- `results/` is in `.gitignore` since commit 617b24d, so the new tables and figures (every
  `*_gapflank_6bpomitted*` one) are not tracked, while the five rewritten `_UTwholegenome` tables are.
- `human_triplets_sitesin_trinucmodel/chrm22.csv` was written again on 2026-12-09 and its
  intronsAR row is not the one in the committed `_sitesin_trinucmodel` tables (5,739,546 positions
  against 6,063,825), so those tables, 4.98 included, are not what the store gives today.
- `scripts/check_blocks_against_fragments.py` is of 2026-12-08: it expects per-gene `intronsAR`
  files and records left unmasked for lack of a focal repeat. To update and run on chromosomes 21
  and 22 against the raw folders of 2026-12-14.
- The wording "ten regions" in notebook 04, `pipeline_constraint_estimates.md`,
  `pipeline_summary.md` and `human_seqtodo_plan.md` (chunk 1).

### MethBase2 sperm HMRs: downloaded, not yet used
Downloaded on 2026-12-17: the hypomethylated regions of the 161 human sperm methylomes of MethBase2
on hg38, in `$DATA_HUMCHIMPORANGOR114/methylation_coordinates_UCSC/methbase2_hg38/`
(`docs/methylation_sources.md`). No command reads them. Left, each to be planned: which methylomes
to keep (64 files have the CpG count of each region, 97 have positions only; coverage was not
downloaded), how to combine their regions into one set, the pipeline's chromosome names, and
placing the regions on the pipeline's regions.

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
  way, and whether `--mask_ref` would avoid the error (`docs/pipeline_downloaddata.md`, "The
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
120 tasks completed; `docs/pipeline_downloaddata.md`, `docs/pipeline_summary.md` and `CLAUDE.md`
describe the new calls. What is left is the open entry "After the RNA-masked extraction". What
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
  reaches 102.3% for distalIG on chromosome 15; `docs/pipeline_downloaddata.md`).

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
