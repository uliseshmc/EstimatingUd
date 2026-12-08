# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What this repository is

A research pipeline (not a distributable library) for estimating Ud, the deleterious mutation rate,
from Human/Chimpanzee/Orangutan whole-genome alignments (Ensembl 114, downloaded with `ensembl_tui`,
CLI `eti`) using `cogent3` substitution models. The analysis code is an installable package with a
Click CLI (`ud`); it runs per chromosome, usually as SLURM array jobs, on multi-terabyte alignment
data stored outside the repo. Read the three documents in `docs/` before changing download,
filtering or model-fitting logic.

## Layout

- `src/estimating_ud/` is the only code that matters.
  - `apps.py`: cogent3 composable apps (species renamers, Human-sequence extractors,
    motif counter, `filter_windows_spscore`).
  - `models.py`: `GNC_CpG_ss` (codon states, cds) and `GT_CpG_ss` (64 trinucleotide states, non-cds),
    registered with cogent3 when the package is imported. `dinuc_models.py` holds the `GDN_CpG*`
    dinucleotide models. **Keep the two modules separate**: both define `make_gn_preds` and friends
    with different bodies, and merging them silently changes the trinucleotide models.
  - `regions.py`: chromosome / submodel / region lists and every on-disk path helper.
  - `genic_coords.py`: where utr5, utr3 and introns lie, from the installed annotation; `ud genic-coords`
    writes the `--ref_coords` tables to `$DATA/genic_coordinates/`.
  - `intergenic_coords.py`: where the intergenic classes lie (the complement of the protein-coding gene
    spans, split into proximal 5', proximal 3' and distal); `ud intergenic-coords` writes the tables to
    `$DATA/intergenic_coordinates/`, replacing what is there.
  - `oman_model.py`: the Oman et al. 2022 trinucleotide mutability model (64 rates), read by
    `stages/mutability.py`.
  - `config.py`: `data_root()` from `DATA_HUMCHIMPORANGOR114`, falling back to `<repo>/.env`
    (gitignored; `.env.example` is the template) so notebooks work however the kernel was started;
    `results_dir()` resolved from the repo (override with `ESTIMATING_UD_RESULTS`), never from the CWD.
  - `stages/`: one module per stage with a plain `run(...)` function; `cli.py` only parses options.
    `constraint.py`, `mutability.py` and `uobs.py` write every table the notebooks plot.
- `scripts/slurm/` (stage wrappers) and `scripts/download/` (eti wrappers) are `--array=1-24` jobs;
  `scripts/submit.sh` creates `logs/` and calls sbatch. Both `_env.sh` files activate `Udenv`,
  `cd "$SLURM_SUBMIT_DIR"`, and refuse to run without `SLURM_ARRAY_TASK_ID` and the data-root env var.
- `notebooks/` (02, 04, 05) only read tables from `results/tables/` and draw figures: no table is
  computed or written there. A calculation a figure needs goes in `src/estimating_ud/stages/` with
  a test. `exploratory/` is the alignment-quality side work and is not held to this.
- `results/tables/` (csv, tracked, written by `ud` commands) and `results/figures/` (png, written
  by the notebooks) are the only outputs in git.
- `tests/` runs on synthetic fixtures built in `conftest.py`; no real data needed. `pytest` takes
  about three minutes because it fits models.
- `archive/` holds the previous generations (`scripts_pre_restructure/` is the script version of this
  pipeline, kept until the rerun has been compared; `Chromosome22_Oran_114/`, `whole_genome_Orangutan/`).
  `unmantained_code/` is explicitly unmaintained. Don't build on any of them or "clean them up"
  unless asked. Same-named files there differ from the package; diff before copying anything.

## Environment

One micromamba env, `Udenv` (`~/micromamba/envs/Udenv`, Python 3.14), runs everything including
downloads. Install: `micromamba create -f environment.yml`, then `pip install --no-deps -r
requirements-udenv.txt` and `pip install --no-deps -e .`. Pins that matter and why:

- `cogent3==2026.10.22`, `scinexus==2026.9.12`: the newer scinexus breaks `eti alignments`
  (`ensembl_tui/cli.py:633`). cogent3 declares a newer scinexus; `pip check` complains; expected.
- `duckdb<2`: duckdb 2.0 removed `fetchone()`, which `eti homologs` uses.
- `cogent3-h5seqs==0.9.1` while `ensembl_tui==0.7.9` pins 0.7.3: reading the existing `install/`
  works; writing a new install with 0.9.1 is unverified (fallback in `docs/pipeline_downloaddata.md`).
- `numba==0.68.1rc2` is the Python 3.14 build; a plain `numba` requirement will not resolve it.

The composable-app machinery is `scinexus` (`from scinexus.composable import define_app`);
`cogent3.app.composable` no longer exists. Fitted-model pickles are version-sensitive: keep one env
across stages 4 and 5. `environment.yml` lists only python and pip on purpose; the pip pins live in
`requirements-udenv.txt` (exact) and `pyproject.toml` (ranges, with comments).

Do not download anything from Ensembl or any other data repository, not even small test sets.

## Running the pipeline

```
export DATA_HUMCHIMPORANGOR114=/path/to/HumChimpOranGor_10_114
ud align-cds      --chrm $chr --submodel singlent   # stage 1: cds only
ud genic-coords                                     # before the utr5/utr3/introns downloads: $DATA/genic_coordinates/
ud intergenic-coords                                # before the intergenic downloads: $DATA/intergenic_coordinates/
ud filter-noncds  --chrm $chr --submodel singlent   # stage 3: every non-cds region, utr5 utr3 introns included (no stage 2)
ud human-seq      --chrm $chr                       # all 9 regions -> human_seq.fa
ud human-triplets --chrm $chr                       # trinucleotide counts of 10 regions on the Human genome
ud fit            --chrm $chr --submodel singlent   # stage 4: fit + pickle, all 9 regions
ud constraint                                       # stage 5: both submodels, chr 1-22 + X
ud constraint --neutral quality                     # stage 5 against the quality-aligned intergenicAR (trinuc only; after fit-spscore)
ud mutability                                       # mutation rates, U_T and lengths per region, chr 1-22 (after human-triplets)
ud uobs                                             # U_obs = constraint (quality neutral) x U_T, chr 1-22
ud quality <masked-databank|masked-concat|filter-spscore|fit-spscore> --chrm $chr [--window 60 --threshold 0.5]
ud quality ens-spscore [--window 60 --threshold 0.5]  # chr 1-22 + X, after fit-spscore
```

`-chrm`/`-submodel` single-dash forms are accepted aliases. Repeat stages 1-4 with
`--submodel trinuc`; the submodel only changes `omit_degenerates(motif_length=1|3)` and the output
label. `human-seq` has no motif-length option and writes the full Human sequence, untruncated.
The mutation rates no longer read it: `ud mutability` reads the counts of `ud human-triplets`.

| Stage | Writes under `$DATA_HUMCHIMPORANGOR114/<region>/chrm<chr>/` |
| --- | --- |
| 1-3 | `singlent_filtered.fa` + `_alnstat.txt`, or `trinucleotide_filtered.fa` + `_alnstat.txt` |
| human-seq | `human_seq.fa` + `human_seq_alnstat.txt` |
| 4 | `sm_output/singlent_lh.pickle` or `sm_output/trinucleotide_lh.pickle` (`trinucleotide`, not `trinuc`) |
| human-triplets | `$DATA_HUMCHIMPORANGOR114/human_triplets/chrm<chr>.csv` |
| 5 | `results/tables/{singlent,trinuc}_ENS.csv`, `_constraint.csv` and `_constraint_mean_sem.csv`; with `--neutral quality`, the three trinuc tables with `_qualityneutral_window<W>_qualitythreshold<T>` before `.csv` |
| mutability | `results/tables/`: `mutability_motiflength3_UTwholegenome.csv`, `average_mutrates_motiflength3_mean_sem_UTwholegenome.csv`, `UT_perregion_perchromosome_motiflength3_UTwholegenome.csv`, `UT_perregion_motiflength3_UTwholegenome.csv`, `length_perregion_UTwholegenome.csv` |
| uobs | `results/tables/Uobs_perregion_perchromosome_UTwholegenome.csv`, `Uobs_perregion_UTwholegenome.csv`, `Uobs_summary_UTwholegenome.csv` (one row: U_obs and the other totals) |
| quality | `nonmasked_alldata_chrm<chr>/`, `singlent_nomasked.fa`, `quality_aligned_chrm<chr>/trinucleotide_filtered_window<W>_qualitythreshold<T>.fa`, `sm_output/trinucleotide_lh_window<W>_qualitythreshold<T>.pickle`; `ens-spscore` writes `results/tables/trinuc_ENS_spscore_window<W>_qualitythreshold<T>.csv` |

Keep the raw `eti` output in `<region>/alldata_chrm<chr>/`. It is not only the input of stages 1-3 and
`human-seq`: U_T on the sites in the trinucleotide model (`docs/human_seqtodo_plan.md`, chunk 6) reads
the fragments again to find the blocks of the filtered alignments.

### Tables, then notebooks

Every table is written by a `ud` command and the notebooks only plot. There is no notebook 01 (the
intergenic coordinate tables come from `ud intergenic-coords`) and no notebook 03 (its calculation
is `ud mutability`).

1. `ud constraint` and `ud constraint --neutral quality` -> `02_summarystats_constraint.ipynb`
   (`constraint_by_region.png`). The trinucleotide bars read the quality-neutral mean/SEM table,
   the constraint U_obs uses; the single-nucleotide bars read the stage 4 one, because the
   quality-aligned intergenicAR is fitted with the trinucleotide model only (`docs/todo.md`).
2. `ud human-triplets` -> `ud mutability` (Oman et al. 2022 trinucleotide mutability, normalised to
   1.34e-8 per site over all ten regions of chromosomes 1-22) -> `04_summarystats_mutability.ipynb`.
3. `ud uobs` (constraint of the quality-neutral table x U_T, per region and chromosome) ->
   `05_Ud_estimation.ipynb` (`proportions_by_region_UTwholegenome.png`,
   `mutrate_by_region_UTwholegenome.png`).

`ud mutability` and `ud uobs` take seconds and read small tables; `ud constraint` loads every fit
(31.5 GB at its peak in the last run alone; submit `05_ens_constraint_tables.sh`, which asks for 40 GB). Notebooks use the `udenv` kernel,
read `results/tables` and write `results/figures` through `config.results_dir`, and are committed
with outputs (nbstripout runs with `--keep-output`; it strips execution counts only).

Five tables in `results/tables/` belong to the earlier method (U_T from `human_seq.fa`, X included)
and are written by nothing any more: `mutability_motiflength3.csv`,
`average_mutrates_motiflength3_mean_sem.csv`, `UT_perregion_motiflength3.csv`,
`length_perregion.csv` and `Uobs_qualityneutral_window60_qualitythreshold0.5.csv`.

### SLURM

Submit from the repo root: `scripts/submit.sh scripts/slurm/04_fit.sh`. Stage 5 is
`05_ens_constraint_tables.sh` (one job, not an array); put `NEUTRAL=quality` in front of
`scripts/submit.sh` for the quality-neutral tables. To limit stage 3, `human-seq` or
stage 4 to some regions, pass a repeatable `--region` to the command, or put
`REGIONS="utr5 utr3 introns"` in front of `scripts/submit.sh` for wrappers 03, 03b and 04. Logs go to
`logs/<jobname>_<jobid>_<task>.{out,err}` (gitignored). The download wrappers print a mask report
after each `eti alignments`; a chromosome where almost every fragment lacks `?` was downloaded
without masking and must be redone (not so for utr5/utr3, whose short pieces mostly contain no
repeat: judge those by the masked share). `AttributeError: 'NotCompleted' object has no attribute
'write'` in a `.err` means an input alignment had length 0. `FileNotFoundError` for `cds/chrmY` in
stage 4 is expected; stage 5 skips Y.

## Things that bite

- **cds files split sequence names on `-`, every other region splits on `:`.** Using the wrong renamer
  silently drops every sequence, because each renamer ends with `take_seqs` on the renamed set.
- `stages/align_cds.py` pins `numpy.seterr(divide="ignore")` on purpose: cogent3 submodules disagree
  on the numpy error state at import time and `progressive_align` legitimately takes `log(0)`.
- `estimating_ud/__init__.py` imports `models` so the two trinuc models are registered; registration
  is guarded, so a reload does not raise.
- The mean/SEM constraint tables and U_obs share one rule, `constraint.used_constraint`: chromosomes
  1-22, a negative constraint counted as 0 (intronsAR on chromosomes 8 and 16). The ENS and
  constraint tables keep X and the values as computed. Change the rule there, not in a notebook.
- `stages/mutability.py` adds with Python's built-in `sum` in a fixed trinucleotide order; that
  reproduces the committed tables to the last digit. Do not replace it with numpy or pandas sums.
- Stage 5 pads the three stop codons into the trinuc cds motif probabilities (1e-12 pseudocount)
  because `GNC_CpG_ss` has no stop states but the intergenicAR matrix does.
- The `scales["CpG"]` entry in both trinuc models is bound to `omega`, not to the CpG predicate
  (see `docs/todo.md`). Stage 5 never reads the scales, so leave it unless asked.
- `utr5`, `utr3` and `introns` are defined by coordinates (`genic_coords.py`), not by where `?` falls.
  Their raw folders must hold `homo_sapiens-<chr>-<start>-<stop>` fragments; stage 3 and `human-seq`
  refuse the earlier per-gene `introns` download.
- The four intergenic classes are defined by `intergenic_coords.py`: genic means protein-coding gene
  spans only, proximal windows are 3 kb and strand-aware (upstream of the gene is proximal 5'). The
  download wrappers refuse a raw folder that already holds fragments unless submitted with
  `REPLACE_EXISTING=1`, which makes `eti` delete the folder first.
- Chromosome Y has no filtered alignment in the coordinate-defined classes (every fragment is
  rejected), so stage 4 and `ud quality filter-spscore`/`fit-spscore` are submitted with `--array=1-23`.
- `ud quality masked-databank` never overwrites: the cogent3 apps write through scinexus `apply_to`,
  which skips every fragment whose output file already exists. To redo it, delete the
  `nonmasked_alldata_chrm<chr>` folders first.
- `.gitignore` ignores `*.csv` except under `results/tables/` and the archived `output_data/` folders.
