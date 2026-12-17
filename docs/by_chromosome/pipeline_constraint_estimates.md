# Model fitting and constraint

These instructions assume `docs/by_chromosome/pipeline_filtering.md` is finished, `Udenv` is active and
`DATA_HUMCHIMPORANGOR114` is set.

## Stage 4: fitting time non-reversible substitution models

```
ud fit --chrm $chr --submodel singlent
ud fit --chrm $chr --submodel trinuc
```

Single-nucleotide fits use cogent3's `GN` model with `time_het="max"` and Orangutan as a
discrete edge. Trinucleotide fits use the models registered by `estimating_ud.models`:
`GNC_CpG_ss` (sense-codon states) for cds with every parameter independent, and
`GT_CpG_ss` (all 64 trinucleotides) for the other regions with `omega` fixed at 1.

The results are pickled to `<region>/chrm<chr>/sm_output/singlent_lh.pickle` or
`trinucleotide_lh.pickle` for cds. A non-cds region is fitted on the alignment stage 3 filtered
with the gap flank (`--gap-flank`, default 6; `docs/by_chromosome/pipeline_filtering.md`), and its pickle carries
the same label: `singlent_lh_gapflank_6bpomitted.pickle` or `trinucleotide_lh_gapflank_6bpomitted.pickle`.
These binaries are sensitive to the library versions: fit and summarise in the same environment.

On the cluster: `scripts/submit.sh scripts/slurm/by_chromosome/04_fit.sh`. The cds fits do not depend on the
flank, so after filtering the non-cds regions again only those eight need fitting:
`REGIONS="intronsAR utr3 utr5 introns intergenicAR distalIG proximal5IG proximal3IG" scripts/submit.sh scripts/slurm/by_chromosome/04_fit.sh --array=1-23`.

## Stage 5: expected number of substitutions and constraint

```
ud constraint
```

For both submodels and chromosomes 1-22 and X, the expected number of substitutions (ENS)
on the Human edge is computed for every region under its own fitted rate matrix and under
the intergenicAR matrix of the same chromosome; constraint is `(ENS_IGAR - ENS)/ENS_IGAR`.
For the trinucleotide cds model the three stop codons, absent from its states, are padded
into the motif probabilities with a 1e-12 pseudocount. intergenicAR appears in the ENS
table as `IGAR`.

`ud constraint` reads the fits of one gap flank (`--gap-flank`, default 6): those of the eight
non-cds regions, intergenicAR included, and the cds fits, which have none. The regions and the
neutral reference therefore went through the same filter (since 2026-12-15).

Outputs: `results/tables/by_chromosome/{singlent,trinuc}_ENS_gapflank_6bpomitted.csv`,
`_constraint_gapflank_6bpomitted.csv` and `_constraint_mean_sem_gapflank_6bpomitted.csv`. Use
`--submodel`, `--chrm` and `--results-dir` to restrict or redirect; on the cluster,
`scripts/submit.sh scripts/slurm/by_chromosome/05_ens_constraint_tables.sh`. The tables without the gap-flank
label (`trinuc_ENS.csv` and the others) are of the filter used before and are written by nothing.

The ENS and constraint tables hold chromosomes 1-22 and X with the constraint as computed. The
mean/SEM table is the plain mean and SEM over chromosomes 1-22, with a negative constraint counted
as 0 (`constraint.used_constraint`); U_obs uses the same values.

Note of 2026-12-15: the quality-aligned intergenicAR is no longer to be the neutral reference
(user's decision). The constraint and U_obs are to be measured against the stage 4 intergenicAR fit,
the tables of `ud constraint` above, for both models. Notebook 02 reads them since 2026-12-15
(`constraint_by_region_gapflank_6bpomitted.png`). Since 2026-12-16 the tables and the figure hold a
ninth region, `intergenic_RNA` (0.110 ± 0.005 in the single-nucleotide model and 0.100 ± 0.004 in
the trinucleotide model, chromosomes 1-22). Since 2026-12-17 it has a U_T across the whole genome, and
`ud uobs` reads the trinucleotide table of `ud constraint` above (`trinuc_constraint_gapflank_6bpomitted.csv`),
no longer the quality-neutral one (`docs/todo.md`, "U_T and U_obs under the gap-flank filter"). The command below need not be run for any
result; with the gap-flank fits it would pair regions filtered with the flank with an intergenicAR
that was not, and write tables whose names end in
`_qualityneutral_window60_qualitythreshold0.5_gapflank_6bpomitted.csv`.

```
ud constraint --neutral quality
```

The same three tables for the trinucleotide model, measured against the intergenicAR fit of the
sp_score-filtered alignment (`ud quality fit-spscore`, `docs/by_chromosome/pipeline_qualityaligned.md`) and not
against the stage 4 intergenicAR fit. Their names end in
`_qualityneutral_window60_qualitythreshold0.5.csv`. This is the constraint U_obs is built on. On
the cluster, `NEUTRAL=quality scripts/submit.sh scripts/slurm/by_chromosome/05_ens_constraint_tables.sh`.

## Mutability, U_T and U_obs

```
ud mutability
ud uobs
```

Both read small tables and take seconds; neither needs a job.

- `ud mutability` reads the trinucleotide counts of `ud human-triplets` for chromosomes 1-22
  (`$DATA/human_triplets/chrm<chr>.csv`, all ten regions), applies the Oman et al. 2022
  trinucleotide mutability model (`src/estimating_ud/oman_model.py`), and rescales so that the mean
  rate over all ten regions is 1.34e-8 per site. It writes
  `mutability_motiflength3_UTwholegenome.csv`,
  `average_mutrates_motiflength3_mean_sem_UTwholegenome.csv`,
  `UT_perregion_perchromosome_motiflength3_UTwholegenome.csv`,
  `UT_perregion_motiflength3_UTwholegenome.csv` and `length_perregion_UTwholegenome.csv`.
- `ud uobs` multiplies the constraint of every region and chromosome (`ud constraint`, trinucleotide
  model, the gap flank of `--gap-flank`, chromosomes 1-22, a negative value counted as 0) by its U_T
  and adds the products up, over nine regions: the eight below and `intergenic_RNA`. It writes
  `Uobs_perregion_perchromosome_UTwholegenome_gapflank_6bpomitted.csv`,
  `Uobs_perregion_UTwholegenome_gapflank_6bpomitted.csv` and
  `Uobs_summary_UTwholegenome_gapflank_6bpomitted.csv`, one row with U_obs and the other totals (number of sites,
  share of the genome, mean mutation rate, U_T, share of U_obs in the genic non-coding regions).

### U_T on the sites in the trinucleotide model

The commands above count every annotated position of a region on the Human genome ("U_T across the
whole genome"). The constraint, however, is estimated on the filtered trinucleotide alignments,
which hold 77.7% of those positions (66% under the gap flank of 6: 1,208,344,953 columns in the
nine regions on chromosomes 1-22, against 1,832,178,277 bp). A second U_T counts those positions
only.

Since 2026-12-17 the second U_T is counted on the alignments the constraint of `ud constraint` is
fitted on: those of the gap flank for every region but cds, nine regions, `intergenic_RNA` among
them. It was counted on chromosomes 1-22 that day (job 25077774), which gives the lower bound of the
U_obs of 6.95: **4.72**. The first table below holds that pair. The second holds the numbers of
2026-12-08: eight regions, the filter without a flank and the quality-neutral constraint. They are
a pair of their own and are not to be set beside 6.95 or 4.72.

The two are an upper and a lower bound for U_T, and so for U_obs:

- **Upper bound: U_T across the whole genome.** Every annotated position of a region is counted. The
  positions with no filtered alignment (not aligned in the three species, masked as a repeat, or in
  a triplet with a gap) are given the constraint measured on the others.
- **Lower bound: U_T on the sites in the trinucleotide model.** Only the positions the constraint
  was measured on are counted. The others add nothing, as if no mutation in them were deleterious.

The bounds are bounds on which positions are counted. The mean mutation rate per site is nearly the
same in both: 1.34e-8 over the eight regions in the lower bound, 1.3429e-8 over the same regions in
the upper bound (there 1.34e-8 is the mean over all ten regions). In the run of 2026-12-08 one
thing raised the lower bound slightly: in intronsAR, positions of overlapping genes were held twice
in the constraint data and counted twice (5.4% of intronsAR, `docs/todo.md`). The gap-flank
alignments hold no position twice in any non-cds region (chromosomes 1-22, from the stretches
tables, 2026-12-17). Under the gap flank two other things are to be kept in mind. The intronsAR
alignment holds the focal repeats inside exons, which across the whole genome are not intronsAR:
0.9% to 3.3% of its bases on chromosomes 19, 21 and 22, so for that region the lower bound is not
counted on a subset of the upper one. And the window of three bases stays inside each run of kept
columns, so 2.5% to 4.2% of the counted positions have no trinucleotide of their own; they enter
U_T with the mean rate of their region.

Run of 2026-12-17: the constraint of `ud constraint` (stage 4 intergenicAR fit as the neutral
reference), the gap flank of 6, nine regions.

| Chromosomes 1-22, nine regions | Sites | Mean mutation rate | U_T | U_obs |
| --- | --- | --- | --- | --- |
| Upper bound, U_T across the whole genome | 1,832,178,277 | 1.3424e-8 | 49.19 | 6.95 |
| Lower bound, U_T on the sites in the trinucleotide model | 1,208,339,352 | 1.34e-8 | 32.38 | 4.72 |

The lower bound is 65.8% of the upper one in U_T and 67.9% in U_obs. Nearly all of the difference is
the number of positions (66.0% of them are counted); the mutation rate of a region differs by 1.2%
or less, except in utr5 (4.7% lower on the filtered positions). Per region, the upper and the lower
U_obs:

| Region | Sites, upper | Sites, lower | Share counted | U_obs, upper | U_obs, lower |
| --- | --- | --- | --- | --- | --- |
| introns | 609,265,871 | 412,967,595 | 0.68 | 2.91 | 1.95 |
| intronsAR | 541,176,838 | 348,605,499 | 0.64 | 1.59 | 1.04 |
| intergenic_RNA | 314,417,776 | 206,351,046 | 0.66 | 0.85 | 0.56 |
| cds | 32,375,843 | 27,407,718 | 0.85 | 0.75 | 0.63 |
| distalIG | 282,135,470 | 178,851,861 | 0.63 | 0.34 | 0.21 |
| utr3 | 25,449,351 | 17,701,647 | 0.70 | 0.23 | 0.16 |
| proximal5IG | 11,817,276 | 6,993,183 | 0.59 | 0.12 | 0.07 |
| utr5 | 3,150,405 | 2,047,911 | 0.65 | 0.10 | 0.06 |
| proximal3IG | 12,389,447 | 7,412,892 | 0.60 | 0.06 | 0.03 |

The share counted of intronsAR is not the share of a subset (see above). Every value is in
`results/tables/by_chromosome/UT_methods_comparison_sitesin_trinucmodel_gapflank_6bpomitted.csv`.

Run of 2026-12-08, for the record: the quality-neutral constraint, the filter without a flank,
eight regions.

| Chromosomes 1-22, eight regions | Sites | Mean mutation rate | U_T | U_obs |
| --- | --- | --- | --- | --- |
| Upper bound, U_T across the whole genome | 1,836,269,398 | 1.3429e-8 | 49.32 | 6.32 |
| Lower bound, U_T on the sites in the trinucleotide model | 1,427,613,861 | 1.34e-8 | 38.26 | 4.98 |

There the lower bound is 77.6% of the upper one in U_T and 78.7% in U_obs, and the mutation rate of
a region differs by 1% or less, except in utr5 (3.8% lower on the filtered positions). The values
per region are in `results/tables/by_chromosome/using_sps_quality/UT_methods_comparison_sitesin_trinucmodel.csv`.

The lower bound is computed with:

```
ud triplets-sitesin-trinucmodel --chrm $chr     # chromosomes 1-22; scripts/slurm/by_chromosome/03d_triplets_sitesin_trinucmodel.sh
ud mutability --sites sitesin_trinucmodel
ud uobs --sites sitesin_trinucmodel
ud compare-sites
```

- `ud triplets-sitesin-trinucmodel` counts the nine regions that have a constraint. For every
  region but cds it reads what stage 3 wrote for the gap flank (`--gap-flank`, 6): the filtered
  trinucleotide alignment, its alnstat file and its stretches table, which has one row per run of
  consecutive kept columns with its place on the genome. A stretch is a block; the Human
  trinucleotides are counted with a window that stays inside it. utr5 and utr3 are read in the
  direction of the gene and the other regions on the plus strand: a stretch of a record written on
  the minus strand is turned back first. Before counting, the stage checks that the stretches are
  the whole alignment, one after the other, that the alignment has the length of its alnstat file,
  and that the Human bases of every stretch are the reference genome at its coordinates; if not,
  it stops and writes no table. For cds it aligns every gene again, as stage 1 does, checks that
  the kept triplets are `trinucleotide_filtered.fa`, column for column, in the three species, and
  cuts the blocks at exon junctions. It writes
  `$DATA/human_triplets_sitesin_trinucmodel_gapflank_6bpomitted/chrm<chr>.csv`, one row per region,
  with the length of the alignment each row was counted on (`aln_length`).
- `ud mutability --sites sitesin_trinucmodel` reads those tables, refuses one whose `aln_length`
  is not the length of the alignment now in the store, and rescales so that the mean rate over the
  nine regions is 1.34e-8 per site. The length in U_T is the length of the blocks. It writes the
  five tables above with `_sitesin_trinucmodel_gapflank_6bpomitted` in place of `_UTwholegenome`.
- `ud uobs --sites sitesin_trinucmodel` reads the same constraint table with the same rule, and
  the U_T of the gap flank of that constraint only, and writes the three U_obs tables
  `Uobs_*_sitesin_trinucmodel_gapflank_6bpomitted.csv`. The three tables without the gap-flank
  label, in `results/tables/by_chromosome/using_sps_quality/`, are of 2026-12-08. The summary has no column for the share of counted
  positions that have a constraint: every counted position has one.
- `ud compare-sites` writes `UT_methods_comparison_sitesin_trinucmodel_gapflank_6bpomitted.csv`:
  per region and in total, the number of sites, mutation rate, U_T and U_obs of both methods and
  their ratio.

A position that the constraint data holds twice (overlapping genes in intronsAR, `docs/todo.md`) is
counted twice here. Six cds genes whose Human coding length is not a multiple of three are in the
constraint data and not in the counts (5,601 bases); the stage log names them. The details and the decisions are
in `docs/by_chromosome/human_seqtodo_plan.md`, chunk 6.

## Figures

Run the notebooks in `notebooks/` with the `Udenv` kernel. They read `results/tables/by_chromosome/` and write
`results/figures/by_chromosome/`; no table is computed or written in a notebook.

- `02_summarystats_constraint.ipynb`: constraint per region for the two models
  (`constraint_by_region.png`). The trinucleotide bars use the quality-neutral table, the
  single-nucleotide bars the stage 4 one; see `docs/todo.md`.
- `04_summarystats_mutability.ipynb`: the tables of `ud mutability`, the share of U_T and of the
  length per region.
- `05_Ud_estimation.ipynb`: the tables of `ud uobs`,
  `proportions_by_region_UTwholegenome_gapflank_6bpomitted.png` and
  `mutrate_by_region_UTwholegenome_gapflank_6bpomitted.png`.
- `04_summarystats_mutability_sitesin_trinucmodel.ipynb` and
  `05_Ud_estimation_sitesin_trinucmodel.ipynb`: the same two notebooks for U_T on the sites in the
  trinucleotide model (`proportions_by_region_sitesin_trinucmodel.png`,
  `mutrate_by_region_sitesin_trinucmodel.png`). There is no copy of notebook 02: the constraint does
  not depend on U_T.

There is no notebook 03: the mutability calculation it held is `ud mutability`.

The `*_mean_sem*.csv` tables keep pandas' unstacked layout (first column `mean`/`sem`, then
`Region`, then the value); `constraint.load_mean_sem` reads it.

Five tables in `results/tables/by_chromosome/using_sps_quality/` belong to the earlier method (U_T from `human_seq.fa`, chromosome X
included) and are written by nothing any more: `mutability_motiflength3.csv`,
`average_mutrates_motiflength3_mean_sem.csv`, `UT_perregion_motiflength3.csv`,
`length_perregion.csv` and `Uobs_qualityneutral_window60_qualitythreshold0.5.csv`.
