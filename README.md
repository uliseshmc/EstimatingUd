# EstimatingUd

A research pipeline for estimating Ud, the deleterious mutation rate, from
Human/Chimpanzee/Orangutan whole-genome alignments (Ensembl 114, downloaded with
`ensembl_tui`) using `cogent3` substitution models.

The analysis code is an installable package under `src/estimating_ud/` with a Click
command line, `ud`, which writes every table. The notebooks in `notebooks/` only read those
tables and draw the figures. SLURM wrappers are in `scripts/`, tables and figures in `results/`. The alignments themselves
(terabytes) stay outside the repository; every command finds them through the
`DATA_HUMCHIMPORANGOR114` environment variable, or through a `.env` file in the repo
root when the variable is not exported.

```
pyproject.toml            package metadata and dependency pins
requirements-udenv.txt    exact pip freeze of the project env (install with --no-deps)
src/estimating_ud/        apps.py, models.py, dinuc_models.py, oman_model.py, fitting.py, ens.py, mutation.py, regions.py, config.py, cli.py,
                          by_chromosome/ (the stages of the analysis by chromosome), deSenaMethylation/ (sperm methylation tables),
                          stages/ (region BED files)
scripts/slurm/            one job per stage, calling `ud`; the wrappers of the analysis by chromosome are in by_chromosome/,
                          those of the methylation tables in deSenaMethylation/
scripts/download/         one array job per region, calling `eti`; the wrappers are in by_chromosome/
scripts/submit.sh         creates logs/ then sbatch
notebooks/                by_chromosome/ for 02, 04, 05: figures from the tables; deSenaMethylation/ for notebook 06;
                          exploratory/ for the alignment-quality work
results/tables, figures   tables written by `ud`, figures drawn by the notebooks; those of the analysis by chromosome in by_chromosome/,
                          those of the methylation data in deSenaMethylation/
tests/                    pytest suite on synthetic fixtures (no real data needed); by_chromosome/ and deSenaMethylation/
                          for the tests of those stages
docs/                     by_chromosome/ for the pipeline documents, read them before changing a stage;
                          deSenaMethylation/ for the methylation data
archive/                  earlier generations of the pipeline, kept for reference only
```

## Install

One micromamba environment, `Udenv`, runs everything, downloads included:

```
micromamba create -f environment.yml
micromamba activate Udenv
pip install --no-deps -r requirements-udenv.txt   # exact versions; see pyproject.toml for why --no-deps
pip install --no-deps -e .
python -m ipykernel install --user --name Udenv
cp .env.example .env   # then edit: DATA_HUMCHIMPORANGOR114=/path/to/HumChimpOranGor_10_114
pytest
```

## Run

```
ud --help
ud align-cds      --chrm 22 --submodel singlent      # stage 1 (cds only)
ud genic-coords                                      # utr5/utr3/gene-span tables, before their download
ud intergenic-coords                                 # intergenic/proximal/distal tables, before their download
ud rna-coords                                        # intergenic RNA gene tables (introns and exons), after intergenic-coords (not yet a region of the pipeline)
ud filter-noncds  --chrm 22 --submodel singlent      # stage 3 (there is no stage 2); nothing kept within --gap-flank (6) columns of a gap
ud human-triplets --chrm 22                          # trinucleotide counts per region on the Human genome
ud fit            --chrm 22 --submodel singlent      # stage 4
ud constraint                                        # stage 5: ENS, constraint and mean/SEM tables in results/tables/by_chromosome/ (*_gapflank_6bpomitted.csv)
ud quality --help                                    # alignment-quality branch (no longer the neutral reference since 2026-12-15)
ud constraint --neutral quality                      # stage 5 against the quality-aligned intergenicAR (trinuc); no longer used
ud mutability                                        # mutation rates, U_T and lengths per region
ud uobs                                              # U_obs per region and chromosome, and its total (constraint of ud constraint, gap flank of 6)
ud triplets-sitesin-trinucmodel --chrm 22            # trinucleotide counts on the filtered trinucleotide alignments (gap flank of 6)
ud mutability --sites sitesin_trinucmodel            # mutation rates, U_T and lengths on those positions only
ud uobs --sites sitesin_trinucmodel                  # their U_obs: constraint and U_T of the same alignments
ud compare-sites                                     # the two U_T side by side (after both ud uobs)
```

U_T is computed in two ways. `ud mutability` and `ud uobs` without `--sites` count every annotated
position of a region on the Human genome (tables ending in `_UTwholegenome`). With `--sites
sitesin_trinucmodel` they count only the positions in the filtered trinucleotide alignments, the
ones the constraint is estimated on (tables ending in `_sitesin_trinucmodel_gapflank_6bpomitted`).
The first is an upper bound for U_T and the second a lower bound;
`docs/by_chromosome/pipeline_constraint_estimates.md` says why. Both hold the nine regions that have a constraint.

Then run notebooks 02, 04 and 05 for the figures, and the `_sitesin_trinucmodel` copies of 04 and
05 for the second U_T; they compute nothing.

Repeat stages 1 to 4 with `--submodel trinuc`. On the cluster, submit the wrappers from the
repo root: `scripts/submit.sh scripts/slurm/by_chromosome/04_fit.sh`. The full order, from download to
Ud, is in `docs/by_chromosome/pipeline_downloaddata.md`, `docs/by_chromosome/pipeline_filtering.md` and
`docs/by_chromosome/pipeline_constraint_estimates.md`. The alignment-quality side branch (`ud quality`) is
described in `docs/by_chromosome/pipeline_qualityaligned.md`. Since 2026-12-15 its fit is no longer to be the
neutral reference of the constraint, and since 2026-12-17 `ud uobs` no longer reads it: it reads
the trinucleotide table of `ud constraint`.
