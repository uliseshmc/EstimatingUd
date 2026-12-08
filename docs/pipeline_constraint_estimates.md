# Model fitting and constraint

These instructions assume `docs/pipeline_filtering.md` is finished, `Udenv` is active and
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
`trinucleotide_lh.pickle`. These binaries are sensitive to the library versions: fit and
summarise in the same environment.

On the cluster: `scripts/submit.sh scripts/slurm/04_fit.sh`.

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

Outputs: `results/tables/{singlent,trinuc}_ENS.csv`, `_constraint.csv` and
`_constraint_mean_sem.csv`. Use `--submodel`, `--chrm` and `--results-dir` to restrict or redirect;
on the cluster, `scripts/submit.sh scripts/slurm/05_ens_constraint_tables.sh`.

The ENS and constraint tables hold chromosomes 1-22 and X with the constraint as computed. The
mean/SEM table is the plain mean and SEM over chromosomes 1-22, with a negative constraint counted
as 0 (`constraint.used_constraint`); U_obs uses the same values.

```
ud constraint --neutral quality
```

The same three tables for the trinucleotide model, measured against the intergenicAR fit of the
sp_score-filtered alignment (`ud quality fit-spscore`, `docs/pipeline_qualityaligned.md`) and not
against the stage 4 intergenicAR fit. Their names end in
`_qualityneutral_window60_qualitythreshold0.5.csv`. This is the constraint U_obs is built on. On
the cluster, `NEUTRAL=quality scripts/submit.sh scripts/slurm/05_ens_constraint_tables.sh`.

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
- `ud uobs` multiplies the constraint of every region and chromosome (quality neutral, chromosomes
  1-22, a negative value counted as 0) by its U_T and adds the products up. It writes
  `Uobs_perregion_perchromosome_UTwholegenome.csv`, `Uobs_perregion_UTwholegenome.csv` and
  `Uobs_summary_UTwholegenome.csv`, one row with U_obs and the other totals (number of sites,
  share of the genome, mean mutation rate, U_T, share of U_obs in the genic non-coding regions).

## Figures

Run the notebooks in `notebooks/` with the `Udenv` kernel. They read `results/tables/` and write
`results/figures/`; no table is computed or written in a notebook.

- `02_summarystats_constraint.ipynb`: constraint per region for the two models
  (`constraint_by_region.png`). The trinucleotide bars use the quality-neutral table, the
  single-nucleotide bars the stage 4 one; see `docs/todo.md`.
- `04_summarystats_mutability.ipynb`: the tables of `ud mutability`, the share of U_T and of the
  length per region.
- `05_Ud_estimation.ipynb`: the tables of `ud uobs`, `proportions_by_region_UTwholegenome.png` and
  `mutrate_by_region_UTwholegenome.png`.

There is no notebook 03: the mutability calculation it held is `ud mutability`.

The `*_mean_sem*.csv` tables keep pandas' unstacked layout (first column `mean`/`sem`, then
`Region`, then the value); `constraint.load_mean_sem` reads it.

Five tables in `results/tables/` belong to the earlier method (U_T from `human_seq.fa`, chromosome X
included) and are written by nothing any more: `mutability_motiflength3.csv`,
`average_mutrates_motiflength3_mean_sem.csv`, `UT_perregion_motiflength3.csv`,
`length_perregion.csv` and `Uobs_qualityneutral_window60_qualitythreshold0.5.csv`.
