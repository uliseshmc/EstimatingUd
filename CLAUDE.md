# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What this repository is

A research pipeline (not a distributable library) for estimating Ud, the deleterious mutation rate,
from Human/Chimpanzee/Orangutan whole-genome alignments (Ensembl 114, downloaded with `ensembl_tui`,
CLI `eti`) using `cogent3` substitution models. The analysis code is an installable package with a
Click CLI (`ud`); it runs per chromosome, usually as SLURM array jobs, on multi-terabyte alignment
data stored outside the repo. Read the three documents `docs/by_chromosome/pipeline_downloaddata.md`,
`pipeline_filtering.md` and `pipeline_constraint_estimates.md` before changing download,
filtering or model-fitting logic.

## Layout

- `src/estimating_ud/` is the only code that matters.
  - `apps.py`: cogent3 composable apps (species renamers, motif counter,
    `filter_windows_spscore`).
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
  - `rna_coords.py`: where the intergenic RNA class lies (all transcripts, introns and exons, of the
    genes of ten RNA biotypes, outside the protein-coding gene spans, without the exons of pseudogenes,
    TEC and IG/TR genes); `ud rna-coords` writes the tables to `$DATA/rna_coordinates/`.
  - `flank_filter.py`: the filter of the non-cds alignment blocks (stage 3). `filter_block` cuts a
    block into slices that lie more than `flank` columns from every gap, runs `omit_degenerates` on
    each, joins them, and returns the kept columns as stretches too.
  - `oman_model.py`: the Oman et al. 2022 trinucleotide mutability model (64 rates), read by
    `by_chromosome/mutability.py`.
  - `blocks_sitesin_trinucmodel.py`: the blocks that make up the filtered trinucleotide alignments,
    placed on the genome. For every region but cds it reads them from the stretches table of stage 3
    and checks their Human bases against the genome; for cds it finds them in the gene alignments made
    again and checks them against `trinucleotide_filtered.fa`. `by_chromosome/triplets_sitesin_trinucmodel.py`
    counts their Human trinucleotides (`docs/by_chromosome/human_seqtodo_plan.md`, chunk 6).
  - `config.py`: `data_root()` from `DATA_HUMCHIMPORANGOR114`, falling back to `<repo>/.env`
    (gitignored; `.env.example` is the template) so notebooks work however the kernel was started;
    `results_dir()` resolved from the repo (override with `ESTIMATING_UD_RESULTS`), never from the CWD.
    `by_chromosome_results_dir("tables" | "figures")` is the folder of the analysis by chromosome,
    `results/{tables,figures}/by_chromosome/`.
  - `fitting.py` (the substitution models of a region and `fit_alignment`), `ens.py` (`human_edge`,
    `region_ens`, `calculate_constraint`, the stop-codon padding) and `mutation.py` (`PERSITE_MU`,
    `normalizer_constant`, `mutation_rates`): the calculation, with no chromosome and no path in it.
    They hold code moved out of the stage modules on 2026-12-17, unchanged, so that an analysis that
    is not by chromosome can import it.
  - `by_chromosome/`: the analysis by chromosome (a region on a chromosome is fitted, and the
    chromosomes are then averaged). One module per stage with a plain `run(...)` function; `cli.py`
    only parses options. `align_cds`, `filter_noncds`, `human_triplets`,
    `triplets_sitesin_trinucmodel`, `fit`, `constraint`, `mutability`, `uobs`, `quality` and
    `_common`. `constraint.py`, `mutability.py` and `uobs.py` write every table the notebooks plot.
  - `deSenaMethylation/`: the six `methylation_*` stages, same form: everything computed from the
    sperm methylation data of GSE222340 in `$DATA/methylation_coordinates/` (moved out of `stages/`
    on 2026-12-17, user's request, who gave the name). Every file of the repo that belongs to that
    data alone is in a folder of that name: the wrappers in `scripts/slurm/deSenaMethylation/`,
    the tests in `tests/deSenaMethylation/`, notebook 06 in `notebooks/deSenaMethylation/`,
    `docs/deSenaMethylation/methylation_data.md`, `results/tables/deSenaMethylation/` and
    `results/figures/deSenaMethylation/` (`config.desena_methylation_results_dir`). The data
    folder itself kept its name. The path helpers (`regions.py`) and the commands (`cli.py`) are
    shared files and stayed. The MethBase2 files (`scripts/methylation/`, `methbase2_hmr.sh`,
    `docs/methylation_sources.md`) are of another data set and were not moved.
  - `stages/`: what belongs to no one analysis, same form: `regions_bed` alone.
  - A second analysis, by annotation windows regardless of chromosome (methylation, recombination,
    maternal mutations), is the user's to write; nothing of it exists yet and where it goes is not
    decided. The rule of the plan of 2026-12-17 that keeps the two apart: it imports nothing from
    `by_chromosome/`, and what both need goes in a top-level module. Today no top-level module
    imports `by_chromosome/`, `deSenaMethylation/` or `stages/` (`cli.py` apart, which imports each stage inside its
    command) and neither of the two imports the other (checked 2026-12-17 with grep); nothing
    enforces it (import-linter is not installed).
- `scripts/slurm/by_chromosome/` holds the nine wrappers of that analysis (`01`, `03`, `03c`, `03d`,
  `04`, `05`, `q1`, `q2`, `q3`), `scripts/slurm/deSenaMethylation/` the four `06*` wrappers, and
  `scripts/slurm/` itself `methbase2_hmr.sh` and `_env.sh`.
  `scripts/download/by_chromosome/` holds the eleven eti wrappers (one per region, and
  `trial_rnamask_chr22.sh`; moved there 2026-12-17, user's request), and `scripts/download/` itself
  their `_env.sh`. The wrappers are mostly `--array=1-24` jobs;
  `scripts/submit.sh` creates `logs/` and calls sbatch. Both `_env.sh` files activate `Udenv`,
  `cd "$SLURM_SUBMIT_DIR"`, and refuse to run without `SLURM_ARRAY_TASK_ID` and the data-root env var.
- `scripts/pipeline_diagram.py` draws `docs/by_chromosome/pipeline_diagram.png` (the figure of
  `docs/by_chromosome/pipeline_summary.md`; redrawn 2026-12-17). The text of every box is in the script: when a
  step, a region or an output name changes, change it there, set `STATUS` and run it in `Udenv`.
- `scripts/methylation/methbase2_hmr.py` is a standalone script, not a `ud` command: it downloaded
  the MethBase2 sperm HMRs through the UCSC REST API (`docs/methylation_sources.md`). Its wrapper is
  `scripts/slurm/methbase2_hmr.sh` (one job, `STEP=trial|full|verify|union` in front of `scripts/submit.sh`).
  `scripts/methylation/regions_hmr_intersect.sh` is run directly, not submitted: bedtools alone.
- `notebooks/by_chromosome/` (02, 04, 05 and the two `_sitesin_trinucmodel` copies; moved there
  2026-12-17, user's request) only read tables from `results/tables/by_chromosome/` and draw figures
  into `results/figures/by_chromosome/`: no table is computed or written there. A calculation a
  figure needs goes in `src/estimating_ud/by_chromosome/` with a test. `exploratory/` is the
  alignment-quality side work and is not held to this.
- `results/tables/` (csv, written by `ud` commands) and `results/figures/` (png, written by the
  notebooks) are the only outputs in git. What the analysis by chromosome writes is one folder down,
  in `results/tables/by_chromosome/` and `results/figures/by_chromosome/` (moved 2026-12-17);
  `methylation_liftover_summary.csv` and the figures of notebook 06 are in
  `results/{tables,figures}/deSenaMethylation/`, and `results/tables/` itself holds no table.
- `docs/by_chromosome/` holds the five `pipeline_*.md`, `pipeline_diagram.png` and
  `human_seqtodo_plan.md` (moved 2026-12-17, user's request); `docs/` itself `todo.md` and
  `methylation_sources.md`.
- `tests/` runs on synthetic fixtures built in `conftest.py`; no real data needed. The tests of the
  stages of `by_chromosome/` are in `tests/by_chromosome/` (`test_stages.py`,
  `test_summary_tables.py`, `test_human_triplets.py`, `test_triplets_sitesin_trinucmodel.py`; moved
  2026-12-17, user's request); the tests of the library modules, `test_cli.py` and `conftest.py`
  stayed. A test file that takes a helper from one in another folder imports it by its full name
  (`from tests.by_chromosome.test_human_triplets import ...`), not relatively. `pytest` takes
  about three minutes because it fits models.
- `archive/` holds the previous generations (`scripts_pre_restructure/` is the script version of this
  pipeline, kept until the rerun has been compared; `Chromosome22_Oran_114/`, `whole_genome_Orangutan/`).
  `unmantained_code/` is explicitly unmaintained. Don't build on any of them or "clean them up"
  unless asked. Same-named files there differ from the package; diff before copying anything.

## Environment

One micromamba env, `Udenv` (`~/micromamba/envs/Udenv`, Python 3.14), runs everything including
downloads. Install: `micromamba create -f environment.yml`, then `pip install --no-deps -r
requirements-udenv.txt` and `pip install --no-deps -e .`. Pins that matter and why:

- `ensembl_tui==0.7.10`, `cogent3==2026.12.11`, `scinexus==2026.10.26`, `duckdb==2.0.1` move
  together (upgraded 2026-12-14): 0.7.10 declares `cogent3>=2026.12.11`, `scinexus>=2026.10.26` and
  `duckdb>=2.0`. The earlier `scinexus==2026.9.12` and `duckdb<2` pins were for 0.7.9 and are gone.
  0.7.10 adds `eti alignments --strict_masking` (with `--mask_shadow`, a sequence with none of the
  listed biotypes is masked entirely); `intergenicAR.sh` and `intronsAR.sh` pass it. It is a flag
  (no file), needs `--mask_shadow` and is refused with `--mask_ref`.
- `cogent3-h5seqs==0.9.1` while `ensembl_tui==0.7.10` pins 0.7.3: `pip check` complains; expected.
  Reading the existing `install/` works; writing a new install with 0.9.1 is unverified
  (`docs/by_chromosome/pipeline_downloaddata.md`).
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
ud rna-coords                                       # after intergenic-coords, before the intergenic_RNA download: $DATA/rna_coordinates/
ud filter-noncds  --chrm $chr --submodel singlent   # stage 3: every non-cds region, utr5 utr3 introns included (no stage 2); nothing kept within --gap-flank (6) columns of a gap
ud human-triplets --chrm $chr                       # trinucleotide counts of the eleven regions of triplet_coords on the Human genome
ud regions-bed                                      # where the eleven regions of triplet_coords lie on the genome, one BED3 file per region (after human-triplets; 5 min and 3.5 GB in the session, no wrapper)
ud fit            --chrm $chr --submodel singlent   # stage 4: fit + pickle, all 10 regions (non-cds: the alignments of --gap-flank, 6)
ud constraint                                       # stage 5: both submodels, chr 1-22 + X, the fits of --gap-flank (6)
ud constraint --neutral quality                     # stage 5 against the quality-aligned intergenicAR (trinuc only; after fit-spscore); no longer used since 2026-12-15
ud mutability                                       # mutation rates, U_T and lengths per region, chr 1-22 (after human-triplets)
ud uobs                                             # U_obs = constraint x U_T, chr 1-22, whole genome, nine regions; reads trinuc_constraint_gapflank_6bpomitted.csv (--gap-flank, 6; after ud constraint and ud mutability)
ud triplets-sitesin-trinucmodel --chrm $chr         # trinucleotide counts of the nine regions on the filtered trinuc alignments of --gap-flank (6) (after stages 1 and 3, trinuc)
ud mutability --sites sitesin_trinucmodel           # the same five tables for U_T on the sites in the trinucleotide model, of --gap-flank (6)
ud uobs --sites sitesin_trinucmodel                 # its U_obs: the constraint and the U_T of the same --gap-flank (6)
ud compare-sites                                    # the two U_T methods side by side (after both ud uobs --gap-flank)
ud methylation-windows --chrm 22 [--window 10000]  # sperm CpG methylation per window (--window repeatable), from $DATA/methylation_coordinates/GSE222340_RAW.tar (docs/deSenaMethylation/methylation_data.md)
ud methylation-windows --chrm 22 --window 1 --cpg-windows-only  # the individual CpG sites: only the windows that list a CpG, no per-sample table
ud methylation-cpg-sites                            # every CpG site of chr 1-22, X, Y in one table per group of samples: ab, a, b (after the line above for every chromosome)
ud methylation-liftover                             # the sites of the three tables on GRCh38, with liftOver and the T2T chain of liftover_data/ (after methylation-cpg-sites; submit 06b_methylation_liftover.sh)
ud methylation-cpg-regions [--samples a]            # every CpG of the GRCh38 genome with its region (the eleven of triplet_coords) and the methylation of one site table (after methylation-liftover; submit 06c_methylation_cpg_regions.sh)
ud methylation-pooled-reads [--samples a]           # methylated reads and reads of every lifted site, added over the samples, from the archive (after methylation-liftover; 18 min and 3.9 GB for the ten samples of a, no wrapper)
ud methylation-grch38-windows [--samples a] [--window 1000]  # per window on GRCh38: mean of the CpG values, and methylated reads over reads (after methylation-cpg-regions and methylation-pooled-reads; seconds, no wrapper)
ud methylation-level-windows [--samples a] [--window 1000] [--threshold 0.5]  # the stretches of consecutive windows with methylation_pooled_reads below, and above, the threshold (after methylation-grch38-windows; seconds, no wrapper)
ud quality <masked-databank|masked-concat|filter-spscore|fit-spscore> --chrm $chr [--window 60 --threshold 0.5]
ud quality ens-spscore [--window 60 --threshold 0.5]  # chr 1-22 + X, after fit-spscore
```

`-chrm`/`-submodel` single-dash forms are accepted aliases. Repeat stages 1-4 with
`--submodel trinuc`; the submodel only changes `omit_degenerates(motif_length=1|3)` and the output
label. `ud human-seq` and its `human_seq.fa` files are gone (removed 2026-12-17, user's decision;
nothing read them): `ud mutability` reads the counts of `ud human-triplets`.

Stage 3 filters every non-cds fragment with a gap flank (since 2026-12-15; user's decisions of
2026-12-14 and 2026-12-15). A gap is a column with `-` in one, two or all three species. Six
alignment columns are removed on each side of every gap (`--gap-flank`, default
`regions.GAP_FLANK`; a `?` column counts as one of the six; the two ends of a fragment are left
alone). The runs of columns left are the slices; each goes through `omit_degenerates`, so a
trinucleotide is read from the first column of its slice. The earlier filter (`omit_degenerates` on
the whole fragment) cannot be run any more. Every file that depends on the filter carries
`_gapflank_<x>bpomitted` at the end of its name, before the extension (`regions.gapflank_label`).
`ud filter-noncds`, `ud fit` and `ud constraint`
take `--gap-flank` and must be given the same value: it names what each reads and writes. cds is
filtered by stage 1 as before and its files have no label. intergenicAR goes through the same
filter, and its stage 4 fit is the neutral reference of every constraint.

There are two U_T, chosen with `--sites` on `ud mutability` and `ud uobs`. `wholegenome` (the
default, label `_UTwholegenome`) counts every annotated position of the Human genome in eleven
regions, and nine of them get a U_T (the eight of before and `intergenic_RNA`, since 2026-12-17).
`sitesin_trinucmodel` (label `_sitesin_trinucmodel_gapflank_<x>bpomitted`) counts only the positions
in the filtered trinucleotide alignments of the same nine regions, those of the gap flank for every
region but cds (since 2026-12-17; before, the eight regions on the alignments of the filter without
a flank), and rescales so that those positions average 1.34e-8 (the constant is taken over the nine
regions, user's decision of 2026-12-17; intergenicAR is not counted). Neither writes a file of the
other. The two are reported together as bounds (user's decision, 2026-12-08): `wholegenome` is the
upper bound of U_T, since it gives every annotated position the constraint measured on the filtered
ones, and `sitesin_trinucmodel` the lower bound, since it counts only the positions the constraint
was measured on. Do not describe either as the estimate on its own, and give no single value
between them: only the pair is reported (user's decision, 2026-12-17). Run of 2026-12-08,
quality-neutral constraint, eight regions, the filter without a flank: U_obs 6.32 (upper) and 4.98
(lower). Run of 2026-12-17, the constraint of `ud constraint` under the gap flank of 6, nine
regions: U_obs 6.95 (upper) and 4.72 (lower), the lower one since job 25077774 of that day counted
the second U_T on chromosomes 1-22. 6.95 and 4.72 are a pair (same constraint table, same nine
regions); 4.98 is the pair of 6.32 and of neither.

| Stage | Writes under `$DATA_HUMCHIMPORANGOR114/<region>/chrm<chr>/` |
| --- | --- |
| 1 (cds) | `singlent_filtered.fa` + `_alnstat.txt`, or `trinucleotide_filtered.fa` + `_alnstat.txt` |
| 3 (non-cds) | `singlent_filtered_gapflank_6bpomitted.fa`, `singlent_filtered_alnstat_gapflank_6bpomitted.txt` and `singlent_filtered_stretches_gapflank_6bpomitted.csv` (where the kept columns lie on the genome), or the three `trinucleotide_filtered_*` files |
| 4 | non-cds: `sm_output/singlent_lh_gapflank_6bpomitted.pickle` or `sm_output/trinucleotide_lh_gapflank_6bpomitted.pickle`; cds: `sm_output/singlent_lh.pickle` or `sm_output/trinucleotide_lh.pickle` (`trinucleotide`, not `trinuc`) |
| human-triplets | `$DATA_HUMCHIMPORANGOR114/human_triplets/chrm<chr>.csv` |
| regions-bed | `$DATA_HUMCHIMPORANGOR114/annotations_coordinates/genomic_regions/<region>.bed`, eleven files, every chromosome in each (written 2026-12-17) |
| triplets-sitesin-trinucmodel | `$DATA_HUMCHIMPORANGOR114/human_triplets_sitesin_trinucmodel_gapflank_6bpomitted/chrm<chr>.csv` (chromosomes 1-22, job 25077774 of 2026-12-17). `human_triplets_sitesin_trinucmodel/` without the label holds the eight-region tables of 2026-12-08, which nothing writes or reads |
| 5 | `results/tables/by_chromosome/{singlent,trinuc}_ENS_gapflank_6bpomitted.csv`, `_constraint_gapflank_6bpomitted.csv` and `_constraint_mean_sem_gapflank_6bpomitted.csv`; with `--neutral quality` (no longer used), the three trinuc tables with `_qualityneutral_window<W>_qualitythreshold<T>` before the gap-flank label. The tables without the gap-flank label are of the earlier filter and are written by nothing |
| mutability | `results/tables/by_chromosome/`: `mutability_motiflength3_UTwholegenome.csv`, `average_mutrates_motiflength3_mean_sem_UTwholegenome.csv`, `UT_perregion_perchromosome_motiflength3_UTwholegenome.csv`, `UT_perregion_motiflength3_UTwholegenome.csv`, `length_perregion_UTwholegenome.csv` |
| uobs | `results/tables/by_chromosome/Uobs_perregion_perchromosome_UTwholegenome_gapflank_6bpomitted.csv`, `Uobs_perregion_UTwholegenome_gapflank_6bpomitted.csv`, `Uobs_summary_UTwholegenome_gapflank_6bpomitted.csv` (one row: U_obs and the other totals). The gap flank of the constraint is at the end of the name; the U_T tables of the whole genome have none |
| mutability, uobs with `--sites sitesin_trinucmodel` | the same eight tables with `_sitesin_trinucmodel` in place of `_UTwholegenome`, all with the gap-flank label at the end (`*_sitesin_trinucmodel_gapflank_6bpomitted.csv`), nine regions; the summary has no `sites_constraint_estimate` and no `fraction_of_sites_constraint_estimate` column. Written 2026-12-17. The eight tables `*_sitesin_trinucmodel.csv` without the label are of 2026-12-08 and are read by nothing |
| compare-sites | `results/tables/by_chromosome/UT_methods_comparison_sitesin_trinucmodel_gapflank_6bpomitted.csv` (written 2026-12-17) |
| methylation-windows | `$DATA_HUMCHIMPORANGOR114/methylation_coordinates/intermediate_files/bychromosome/chrm<chr>_window<W>_{persample,mean,samples}.csv`; with `--cpg-windows-only`, `chrm<chr>_window<W>_{mean_cpgwindows,samples}.csv` |
| methylation-cpg-sites | `$DATA_HUMCHIMPORANGOR114/methylation_coordinates/intermediate_files/methylation_CpGsites_{ab,a,b}_CHM13.csv` |
| methylation-liftover | `$DATA_HUMCHIMPORANGOR114/methylation_coordinates/intermediate_files/methylation_CpGsites_{ab,a,b}_GRCh38.csv`, `methylation_coordinates/liftover_data/methylation_CpGsites_CHM13_unmapped.bed`, `methylation_coordinates/liftover_data/methylation_CpGsites_{ab,a,b}_CHM13_dropped.csv`, `results/tables/deSenaMethylation/methylation_liftover_summary.csv` |
| methylation-cpg-regions | `$DATA_HUMCHIMPORANGOR114/methylation_coordinates/CpGs_GRCh38_regions_methylation_<samples>.csv` and, beside it, `CpGs_GRCh38_regions_methylation_<samples>_summary.csv` (user's decision, 2026-12-16: the summary is kept with the methylation data, not in `results/tables/`) |
| methylation-pooled-reads | `$DATA_HUMCHIMPORANGOR114/methylation_coordinates/intermediate_files/methylation_CpGsites_<samples>_GRCh38_pooledreads.csv` |
| methylation-grch38-windows | `$DATA_HUMCHIMPORANGOR114/methylation_coordinates/CpGs_GRCh38_methylation_<samples>_window<W>.csv` |
| methylation-level-windows | `$DATA_HUMCHIMPORANGOR114/methylation_coordinates/CpGs_lowmethylation_<samples>_windows.csv` and `CpGs_highmethylation_<samples>_windows.csv`; with another window or threshold, `_window<W>_threshold<T>` at the end of the names |
| quality | `nonmasked_alldata_chrm<chr>/`, `singlent_nomasked.fa`, `quality_aligned_chrm<chr>/trinucleotide_filtered_window<W>_qualitythreshold<T>.fa`, `sm_output/trinucleotide_lh_window<W>_qualitythreshold<T>.pickle`; `ens-spscore` writes `results/tables/by_chromosome/trinuc_ENS_spscore_window<W>_qualitythreshold<T>.csv` |

Keep the raw `eti` output in `<region>/alldata_chrm<chr>/`. It is not only the input of stages 1-3:
`ud triplets-sitesin-trinucmodel` (`docs/by_chromosome/human_seqtodo_plan.md`, chunk 6) aligns every
cds gene again from `cds/alldata_chrm<chr>/`. For the other regions it reads what stage 3 wrote and
not the fragments, so keep the three `trinucleotide_filtered_*_gapflank_6bpomitted` files together.

### Tables, then notebooks

Every table is written by a `ud` command and the notebooks only plot. There is no notebook 01 (the
intergenic coordinate tables come from `ud intergenic-coords`) and no notebook 03 (its calculation
is `ud mutability`).

1. `ud constraint` -> `notebooks/by_chromosome/02_summarystats_constraint.ipynb` (`constraint_by_region_gapflank_6bpomitted.png`;
   `FLANK` in its first code cell). Both series read the mean/SEM tables of the gap flank
   (`{singlent,trinuc}_constraint_mean_sem_gapflank_6bpomitted.csv`), measured against the stage 4
   fit of the flank-filtered intergenicAR, so they differ in the model only. It draws the regions of
   `regions.CONSTRAINT_REGION_LABELS`: the nine regions of U_obs. This is
   not the constraint `ud uobs` reads (item 3).
2. `ud human-triplets` -> `ud mutability` (Oman et al. 2022 trinucleotide mutability, normalised to
   1.34e-8 per site over every counted region of chromosomes 1-22) -> `04_summarystats_mutability.ipynb`.
3. `ud uobs` (constraint of `trinuc_constraint_gapflank_6bpomitted.csv` x U_T, per region and
   chromosome, nine regions) -> `05_Ud_estimation.ipynb`
   (`proportions_by_region_UTwholegenome_gapflank_6bpomitted.png`,
   `mutrate_by_region_UTwholegenome_gapflank_6bpomitted.png`; `FLANK` in its first code cell).
4. `ud triplets-sitesin-trinucmodel` -> `ud mutability --sites sitesin_trinucmodel` ->
   `ud uobs --sites sitesin_trinucmodel` -> `04_summarystats_mutability_sitesin_trinucmodel.ipynb` and
   `05_Ud_estimation_sitesin_trinucmodel.ipynb`
   (`proportions_by_region_sitesin_trinucmodel_gapflank_6bpomitted.png`,
   `mutrate_by_region_sitesin_trinucmodel_gapflank_6bpomitted.png`). The copies differ from notebooks
   04 and 05 in the `SITES` value of the first code cell, in `FLANK` of notebook 04 (`None` across
   the whole genome, whose U_T does not depend on the filter; `GAP_FLANK` in the copy) and in the
   text; change the plotting code in both. The two copies read the gap-flank tables since
   2026-12-17 and were run that day, after those tables were written.

The four notebooks take their regions and the names on the x axis from
`mutability.region_labels(SITES)`: the nine regions with a constraint, for both U_T. The four
were run on 2026-12-17.

`ud mutability` and `ud uobs` take seconds and read small tables; `ud constraint` loads every fit
(31.5 GB at its peak in the last run alone; submit `05_ens_constraint_tables.sh`, which asks for 40 GB). Notebooks use the `udenv` kernel,
read `results/tables/by_chromosome` and write `results/figures/by_chromosome` through
`config.by_chromosome_results_dir`, and are committed
with outputs (nbstripout runs with `--keep-output`; it strips execution counts only).

`results/tables/by_chromosome/using_sps_quality/` and
`results/figures/by_chromosome/using_sps_quality/` hold what was made
before the gap-flank filter (moved 2026-12-17, user's decision; the user moved the figures, and the
27 tables without `_gapflank_6bpomitted` followed): every table and figure named in the next
paragraph, the six `{singlent,trinuc}_{ENS,constraint,constraint_mean_sem}.csv` of the earlier
filter, the eight `*_sitesin_trinucmodel.csv` of 2026-12-08, the three `trinuc_*_qualityneutral_*`
tables and `trinuc_ENS_spscore_window60_qualitythreshold0.5.csv`. Not all of them used the
quality-aligned neutral reference; the folder is "before the flank". No command reads or writes
there: `ud quality ens-spscore` and `ud constraint --neutral quality` would still write into
`results/tables/by_chromosome/` itself, and `notebooks/exploratory/ens_quality_aligned.ipynb` still
looks for `trinuc_ENS.csv` and the spscore table in `results/tables/by_chromosome/`. Six tables
without the label are not in it because they are current: the five `*_UTwholegenome.csv` U_T tables
in `results/tables/by_chromosome/` (read by `ud uobs` and notebooks 04 and 05; that U_T does not
depend on the filter) and `methylation_liftover_summary.csv` in `results/tables/deSenaMethylation/`.
`results/figures/alignment_quality/` was left where it is, and `results/figures/methylation_data/`
too, until it became `results/figures/deSenaMethylation/` later that day.

Five tables of `results/tables/by_chromosome/using_sps_quality/` belong to the earlier method (U_T from `human_seq.fa`, X included)
and are written by nothing any more: `mutability_motiflength3.csv`,
`average_mutrates_motiflength3_mean_sem.csv`, `UT_perregion_motiflength3.csv`,
`length_perregion.csv` and `Uobs_qualityneutral_window60_qualitythreshold0.5.csv`.
Since 2026-12-17 nothing writes these either: the three `Uobs_*_UTwholegenome.csv` and the three
`Uobs_*_sitesin_trinucmodel.csv` without a gap-flank label (quality-neutral constraint, 6.32 and
4.98), `UT_methods_comparison_sitesin_trinucmodel.csv`, and the figures
`proportions_by_region_UTwholegenome.png` and `mutrate_by_region_UTwholegenome.png`. The three
whole-genome ones no longer agree with the `_UTwholegenome` U_T tables of
`results/tables/by_chromosome/`, which hold nine regions.

`notebooks/deSenaMethylation/06_methylation_windows.ipynb` plots the mean tables of `ud methylation-windows` and the two files of
the paper (figures in `results/figures/deSenaMethylation/`). It is the one notebook that reads its
tables from the data store, not from `results/tables/` (user's decision, 2026-12-09). A group of
samples gets the plain mean of the samples' weighted averages, only where every sample has reads,
as in the paper's tables; do not weight the samples by their reads (user's decision, 2026-12-09).
The individual CpG sites (`--window 1 --cpg-windows-only`) are the exception since 2026-12-15 (user's
decision): there a group's value is the plain mean of its samples that have reads, empty only where
none has. Do not give the window tables that rule, and do not filter the site tables by reads.
The positions of the methylation files are on T2T-CHM13, not GRCh38 (`docs/deSenaMethylation/methylation_data.md`).
The lift-over to GRCh38 uses the T2T consortium's chain `chm13v2-grch38.chain` only (user's decision,
2026-12-15: one-to-one, same chromosome only); read its table with the chromosome columns as text.
`methylation_coordinates/` itself holds only the final tables (`CpGs_GRCh38_regions_methylation_<samples>.csv`
with its summary, `CpGs_GRCh38_methylation_<samples>_window<W>.csv` and
`CpGs_{low,high}methylation_<samples>_windows.csv`), the archive and `liftover_data/`. The tables
computed on the way are in `methylation_coordinates/intermediate_files/` (user's decision,
2026-12-16, moved that day; `regions.methylation_intermediate_dir`): the three site tables
`methylation_CpGsites_{ab,a,b}_CHM13.csv` (all 20 samples, time point a, time point b), their lifts
to GRCh38 `methylation_CpGsites_{ab,a,b}_GRCh38.csv` (written 2026-12-15: 33,887,750 sites on
CHM13, 27,763,615 on GRCh38, the same sites in the three), the pooled reads
`methylation_CpGsites_<samples>_GRCh38_pooledreads.csv`, and `bychromosome/`, which holds every
per-chromosome table and the paper's two files (user's decision, 2026-12-14). A new kind of
methylation file gets its folder from the path helper in `regions.py`: a final table from
`methylation_dir`, anything else from `methylation_intermediate_dir`. The single tables of the earlier site rule
(`methylation_CpGsites_CHM13.csv`, `methylation_CpGsites_GRCh38.csv`) were deleted on 2026-12-16
(user's decision); their values are the `ab` tables' where `samples_with_reads` is 20.
Its density figures draw three lines (user's decisions, 2026-12-11): the CpG sites with at least
5 reads in every one of the 20 samples (`mean_cpgwindows` tables of windows of 1, `min_reads`
column), the 100 b windows and the 1 kb windows. The paper's 100 kb and 10 kb files are not in
them, and 10 b windows are not computed.

### SLURM

Submit from the repo root: `scripts/submit.sh scripts/slurm/by_chromosome/04_fit.sh` (the nine
wrappers of the analysis by chromosome are in `scripts/slurm/by_chromosome/` since 2026-12-17; the
`06*` methylation wrappers are in `scripts/slurm/deSenaMethylation/` and `methbase2_hmr.sh` in
`scripts/slurm/`). Stage 5 is
`05_ens_constraint_tables.sh` (one job, not an array); put `NEUTRAL=quality` in front of
`scripts/submit.sh` for the quality-neutral tables. To limit stage 3 or
stage 4 to some regions, pass a repeatable `--region` to the command, or put
`REGIONS="utr5 utr3 introns"` in front of `scripts/submit.sh` for wrappers 03 and 04.
Wrappers 03, 04 and 05 use the default gap flank (6); `GAP_FLANK=<columns>` in front of
`scripts/submit.sh` gives another, and must be the same for the three. The cds fits do not depend on
the flank: after filtering again, fit the nine non-cds regions alone (the `REGIONS` line in `04_fit.sh`).
`03d_triplets_sitesin_trinucmodel.sh` is `--array=1-22` (no X, no Y; 8 GB, 2 h asked, for which
Slurm allocates 2 CPUs a task; job 25077774 of 2026-12-17 took 40 s to 12 min 12 s a task, chromosome 2 the
longest, and 1.4 GB at most; `GAP_FLANK` as for wrappers 03, 04 and 05).
`06_methylation_windows.sh` is `--array=1-24` (8 GB, 1 h; four window sizes, or `WINDOWS="..."`; 100 b
windows need `--mem=32G` after the wrapper's name, the sites, `WINDOWS="1" CPG_WINDOWS_ONLY=1`, `--mem=24G`).
`06a_methylation_cpg_sites.sh` (8 GB, 30 min) and `06b_methylation_liftover.sh` (24 GB, 2 h) are one job
each, not arrays, and run in that order after the sites. `06c_methylation_cpg_regions.sh` is one job
too (`SAMPLES=ab` or `b` in front of `scripts/submit.sh` for another site table; time point `a` by
default; 24 GB, 1 h asked, 5 min 26 s and 6.7 GB used by job 25068676 of 2026-12-16, which wrote
the table of time point `a`: 29,401,360 CpGs, 27,763,615 of them in the methylation table; the
tables of `ab` and `b` were not written). Logs go to
`logs/<jobname>_<jobid>_<task>.{out,err}` (gitignored). The download wrappers print a mask report
after each `eti alignments`; a chromosome where almost every fragment lacks `?` was downloaded
without masking and must be redone (not so for utr5/utr3, whose short pieces mostly contain no
repeat: judge those by the masked share). `AttributeError: 'NotCompleted' object has no attribute
'write'` in a `.err` means an input alignment had length 0. `FileNotFoundError` for `cds/chrmY` in
stage 4 is expected; stage 5 skips Y.

## Things that bite

- **The package was split on 2026-12-17 (user's decision), with no change of what is computed.** The
  ten by-chromosome stage modules went from `stages/` to `by_chromosome/`, their nine wrappers to
  `scripts/slurm/by_chromosome/`, their tables and figures to `results/{tables,figures}/by_chromosome/`,
  and the model, ENS and mutation-rate functions to `fitting.py`, `ens.py` and `mutation.py`. No
  command changed its name or its options and nothing moved in the data store. For the commands of
  that analysis (`ud constraint`, `ud mutability`, `ud uobs`, `ud compare-sites`,
  `ud quality ens-spscore`), `--results-dir X` means `X/tables/by_chromosome/`
  (`cli.by_chromosome_tables_dir_of`); for `ud methylation-liftover` it means
  `X/tables/deSenaMethylation/` (`cli.desena_methylation_tables_dir_of`).
  `by_chromosome/fit.py` and `constraint.py` still give the moved names (`fit.model_for`,
  `constraint.human_edge`), imported from the library modules. A document or a log written before
  that day names the earlier paths.
- A model fit is not the same number twice: two runs on the same alignment differed by up to 0.009
  in lnL and 3e-5 in the constraint on the synthetic fixtures (2026-12-17). So
  `tests/by_chromosome/test_stages.py` pins the fits with tolerances, and a fit made again is compared with a
  table by tolerance, not by checksum. ENS and constraint from a saved pickle are the same number
  every time.
- **cds files split sequence names on `-`, every other region splits on `:`.** Using the wrong renamer
  silently drops every sequence, because each renamer ends with `take_seqs` on the renamed set.
- `by_chromosome/align_cds.py` pins `numpy.seterr(divide="ignore")` on purpose: cogent3 submodules disagree
  on the numpy error state at import time and `progressive_align` legitimately takes `log(0)`.
- `estimating_ud/__init__.py` imports `models` so the two trinuc models are registered; registration
  is guarded, so a reload does not raise.
- The mean/SEM constraint tables and U_obs share one rule, `constraint.used_constraint`: chromosomes
  1-22, a negative constraint counted as 0 (under the gap flank: distalIG on chromosome 22 in both
  models and intronsAR on chromosome 16 in singlent; under the earlier filter, intronsAR on
  chromosomes 8 and 16). The ENS and
  constraint tables keep X (it stays there: user's decision, 2026-12-17) and the values as
  computed. Change the rule there, not in a notebook.
- **The quality-aligned intergenicAR is no longer the neutral reference** (user's decisions,
  2026-12-15 and 2026-12-17): the constraint and U_obs are measured against the stage 4
  intergenicAR fit (`ud constraint`, `--neutral main`). Notebook 02 followed on 2026-12-15 and
  `ud uobs` on 2026-12-17 (`uobs.NEUTRAL = "main"`, `uobs.constraint_path`): it reads
  `trinuc_constraint_gapflank_<x>bpomitted.csv` and has no `--window` or `--threshold`. A
  quality-neutral table in the tables folder is never read in its place. Do not submit
  `ud quality` or `ud constraint --neutral quality` for a result, and do not describe a
  quality-neutral number (6.32, 4.98) as the current estimate.
- **The gap-flank filter reaches both U_T methods since 2026-12-17, and both bounds are computed
  under it: U_obs 6.95 (upper) and 4.72 (lower).** `ud triplets-sitesin-trinucmodel`, `ud uobs` and
  `ud compare-sites` take `--gap-flank` (default 6), and `ud mutability` takes it with
  `--sites sitesin_trinucmodel` only (default 6; refused with the whole genome, whose U_T does not
  depend on the filter). The flank is part of the sites: `mutability.sites_of("sitesin_trinucmodel",
  flank)` names the count folder, the five U_T tables and the alignments the counts are checked
  against, and raises without a flank; `mutability.sites_of("wholegenome")` raises with one.
  `ud uobs --sites sitesin_trinucmodel --gap-flank x` reads the constraint of flank x and the U_T
  of flank x (`uobs.ut_sites`), never the unlabelled `*_sitesin_trinucmodel.csv` tables of
  2026-12-08, so the constraint and the U_T are of the same alignments. The refusal of before
  (the constraint table held `intergenic_RNA`, that U_T did not) no longer triggers: both hold the
  nine regions. What stands in its place is the label and one check: `ud mutability --sites
  sitesin_trinucmodel` refuses a count table whose `aln_length` column is not the length in the
  alnstat file of the alignment now in the store (`mutability.check_counted_alignments`), so
  filtering again (stage 1 or 3) means counting again. It does not see a fit made from another
  file: on chromosomes 21 and 22 the alignment inside every trinuc pickle was the file counted, in
  the three species (checked 2026-12-17, by hand). `uobs.table_paths` and `uobs.run` have no
  default for the flank. The path helpers of `regions.py` take `flank` and give the unlabelled
  name without it; cds relies on that (`region_flank`). Stages 3, 4 and 5 were run with the new
  filter on 2026-12-15 and 16 (jobs 25060645, 25068238 and 25068734: the eight non-cds regions,
  chromosomes 1-22 and X, both models), and on `intergenic_RNA` on 2026-12-16 (jobs 25069135,
  25070106 and 25070499).
- `flank_filter.filter_block` works the kept columns out twice: `omit_degenerates` per slice, and
  `kept_stretches`, which exists because `omit_degenerates` does not say which columns it kept. It
  raises unless the two agree, so change both together. Ask cogent3 for gaps with
  `get_gap_array(include_ambiguity=False)`: by default `?` counts as a gap and every masked repeat
  would get a flank. A cogent3 `concat` result has no `source`; `filter_block` puts it back.
- The `*_stretches_gapflank_<x>bpomitted.csv` table of stage 3 is read by
  `ud triplets-sitesin-trinucmodel` (the trinuc one; the singlent one has no reader). A fragment
  whose Human record cannot be placed (a name of another form, or a length that is not the one of
  its name) is filtered all the same and its rows have empty `strand`, `genome_start` and
  `genome_stop`; `ud filter-noncds` prints how many, and the counting command stops the chromosome
  on such a row (user's decision, 2026-12-17). There is none in the trinuc tables of chromosomes
  1-22 (2026-12-17). On chromosomes 19, 21 and 22 every stretch of the nine regions was placed and
  its Human bases were the genome at its coordinates. 52% of the stretches are of records written
  on the minus strand: their bases in the filtered file are the reverse complement of the genome
  and are turned back before counting (`blocks_sitesin_trinucmodel.stretch_pieces`). A change
  there that counts them as written passes every refusal; the tests compare the counts with the
  chromosome read on the plus strand.
- `mutation.py` (`normalizer_constant`, `mutation_rates`) and `by_chromosome/mutability.py` add with
  Python's built-in `sum` in a fixed trinucleotide order; that reproduces the committed tables to
  the last digit. Do not replace it with numpy or pandas sums.
- `mutability` and `uobs` take the sites as an argument (`mutability.sites_of("wholegenome")`,
  `mutability.sites_of("sitesin_trinucmodel", flank)`); there is no module-level label. Every table
  path, count folder and region list comes from it, so `ud uobs --sites X` can only read the U_T of
  `ud mutability --sites X`. Keep it that way: a label that only renamed the outputs would let one
  method's U_T be written under the other's name. A notebook passes `FLANK` to
  `mutability.table_paths(TABLES, SITES, FLANK)`: `None` across the whole genome.
- Which regions get a U_T is said per set of sites, `mutability.Sites.ut_regions`. Since 2026-12-17
  it is the nine of `regions.CONSTRAINT_REGION_LABELS` for both (`regions.REGION_LABELS` and
  `FIGURE_REGIONS`, the eight, are gone). `mutability.figure_regions` has no default regions, and
  `mutability.region_labels(sites)` gives a notebook the regions and names of its sites. `ud uobs`
  takes the same list and refuses a constraint table that does not hold exactly those regions
  ("lacks ..." or "also holds ..."), and `ud compare-sites` refuses two U_obs tables of different
  regions. Neither is to be worked around by leaving rows out.
- `numb_sites_ratio` of `ud compare-sites` is not the share of a subset for intronsAR: its alignment
  holds the focal repeats inside exons, which across the whole genome are `other` or `cds` (0.9%
  to 3.3% of its bases on chromosomes 19, 21 and 22, counted 2026-12-17). The other eight regions
  are subsets on those chromosomes.
- On the sites in the trinucleotide model the window stays inside each stretch (user's decision,
  2026-12-17, as decision 6B before): a stretch of L bases gives L - 2 trinucleotides and counts L
  positions, so 2.5% to 4.2% of the positions have no window of their own (mean stretch 47 to 72
  bases). The neighbouring genome base is not used.
- `ud triplets-sitesin-trinucmodel` writes a table only if, for every region but cds, the stretches
  of stage 3 follow one another over the whole filtered alignment, that alignment has the length of
  its alnstat file, and the Human bases of every stretch are the genome at its coordinates. It does
  not compare the Chimpanzee and Orangutan rows with anything: that the file is what stage 3 kept is
  checked in stage 3 (`flank_filter.filter_block`). For cds it writes only if the blocks of the
  genes aligned again are `trinucleotide_filtered.fa` exactly, in the order of the data store
  (`os.listdir` order, not sorted), in the three species; a cds gene whose Human record is not its
  annotated coding sequence stops the chromosome. It removes the chromosome's earlier table first,
  so a run that stops leaves none. The earlier non-cds path (blocks found again in the raw fragments
  with the filter without a flank) was removed on 2026-12-17 (user's decision): the eight-region
  tables of 2026-12-08 cannot be counted again.
- Comparing mutation rates (about 1e-8) with `numpy.isclose` needs `atol=0`: the default `atol=1e-8`
  makes any two rates "close".
- Stage 5 pads the three stop codons into the trinuc cds motif probabilities (1e-12 pseudocount)
  because `GNC_CpG_ss` has no stop states but the intergenicAR matrix does.
- The `scales["CpG"]` entry in both trinuc models is bound to the CpG predicate since 2026-12-17
  (`cpgdecay = ssym_preds[-2]`; before, to `omega`, see `docs/todo.md`). The rate parameters and
  the likelihood did not change, and nothing reads the scales. Which scales a fit pickled before
  that day gives was not checked.
- `utr5`, `utr3` and `introns` are defined by coordinates (`genic_coords.py`), not by where `?` falls.
  Their raw folders must hold `homo_sapiens-<chr>-<start>-<stop>` fragments; stage 3 refuses
  the earlier per-gene `introns` download.
- `intronsAR` is extracted from the same `genes_merged` table with `--mask_shadow` (since
  2026-12-09; before, one fragment per gene, which held the positions of overlapping genes more than
  once). Its raw folders must hold coordinate-named fragments too (`regions.COORDINATE_NAMED_REGIONS`).
  Focal repeats inside exons stay in it (user's decision, 2026-12-09). Since 2026-12-14 it and
  intergenicAR are extracted with `--mask_shadow focalAR_1column.txt --strict_masking`: a record
  with no focal repeat is masked entirely (before, entirely unmasked). RNA sequence inside a focal
  repeat stays in both (user's decision, 2026-12-14).
- The four intergenic classes are defined by `intergenic_coords.py`: genic means protein-coding gene
  spans only, proximal windows are 3 kb and strand-aware (upstream of the gene is proximal 5'). The
  download wrappers refuse a raw folder that already holds fragments unless submitted with
  `REPLACE_EXISTING=1`, which makes `eti` delete the folder first.
- proximal5IG, proximal3IG and distalIG are extracted with `RNA_allAR_1column.txt` (since
  2026-12-14; user's decisions): twelve RNA gene biotypes, each masked as the whole gene, introns
  included (so mostly lncRNA gene span), then all repeats. No `--mask_ref` in any wrapper: every
  species is masked from its own annotation, and `lincRNA` and `Y_RNA` are in the list for the
  chimpanzee and the orangutan. introns, utr5 and utr3 do not mask RNA genes; pseudogenes, TEC and
  IG/TR are masked nowhere. On chromosome 22 the columns that pass stage 3 fall by 53% (distalIG),
  36% (proximal5IG) and 24% (proximal3IG) (`docs/by_chromosome/pipeline_downloaddata.md`).
- **Only the raw folders of distalIG, proximal5IG, proximal3IG, intergenicAR and intronsAR are of
  the calls of 2026-12-14** (all 24 chromosomes, finished 2026-12-15). Stages 3 to 5 were run on
  them on 2026-12-15 and 16, so every `*_gapflank_6bpomitted*` file and table is of those calls.
  The quality branch has not been run on them: the files without the gap-flank
  label (filtered alignments, fits and tables), `nonmasked_alldata_chrm*` and
  `quality_aligned_chrm*` are of the earlier extractions. `ud triplets-sitesin-trinucmodel` reads
  the gap-flank files since 2026-12-17, so its counts are of the calls of 2026-12-14. Check the dates of
  `<region>/chrm<chr>/*_filtered*.fa` against the raw folder before describing a result as
  RNA-masked.
- **The whole-genome U_T and U_obs are of the extraction of 2026-12-14 since 2026-12-17.**
  `triplet_coords` builds eleven regions (since 2026-12-16): proximal5IG, proximal3IG and distalIG
  without the RNA genes (`RNA_allAR_1column.txt`), and `intergenic_RNA` (the `rna_coords` table
  minus the repeats of `allAR_1column.txt`, read on the plus strand like introns).
  `ud human-triplets` was run again on chromosomes 1-22 and X on 2026-12-17 (job 25076786; it
  overwrote the ten-region tables of 2026-12-07, no copy kept, user's decision; they can be had
  again from the module at commit 617b24d). Checked that day: the six other regions are the
  counts of before on every chromosome, and on chromosomes 1-22 the three intergenic regions lost
  318.5 Mb, 314,417,776 bp to `intergenic_RNA` and 4.1 Mb to `other`. `ud mutability` and
  `ud uobs` were run into the tables folder the same day, and notebooks 04 and 05 after them:
  U_T 49.19 over nine regions (49.32 over the eight of 2026-12-08), `intergenic_RNA` 8.14,
  distalIG 7.21 (was 15.05), proximal5IG 0.39, proximal3IG 0.34, the five genic regions higher by
  4 parts in a million (the constant). **U_obs 6.95**, the upper bound, with the constraint of
  `ud constraint` under the gap flank of 6: introns 2.91, intronsAR 1.59, `intergenic_RNA` 0.85,
  cds 0.75, distalIG 0.34, utr3 0.23, proximal5IG 0.12, utr5 0.10, proximal3IG 0.06; one
  negative constraint used as 0 (distalIG, chromosome 22). It cannot be set beside 6.32: the
  neutral reference, the filter and the regions all differ. `build_blocks` takes
  the RNA genes (`RnaMask`) with no default.
- **The lower bound under the gap flank of 6 is U_obs 4.72** (2026-12-17; job 25077774 counted
  chromosomes 1-22, then `ud mutability --sites sitesin_trinucmodel`, `ud uobs --sites
  sitesin_trinucmodel` and `ud compare-sites` in the session, and the two notebook copies). It is
  the pair of 6.95: the same constraint table, the same nine regions, the same negative constraint
  used as 0 (distalIG, chromosome 22). 1,208,339,352 positions are counted, 66.0% of the
  1,832,178,277 of the whole-genome U_T, and U_T is 32.38 by construction (2 x 1.34e-8 x the
  positions; 49.19 across the whole genome). Per region: introns 1.95, intronsAR 1.04, cds 0.63,
  `intergenic_RNA` 0.56, distalIG 0.21, utr3 0.16, proximal5IG 0.07, utr5 0.06, proximal3IG 0.03.
  The lower U_obs is 0.68 of the upper one, between 0.59 (proximal5IG) and 0.84 (cds) per region;
  the mean mutation rate of a region differs by at most 1.2% between the two, but for utr5 (4.7%
  lower on the filtered sites). Checked that day on the 22 count tables: each region's `aln_length`
  adds up to the columns of its filtered alignments, the cds rows are those of 2026-12-08 on every
  chromosome, and no position of a non-cds region is held twice. That the alignment inside each
  fit pickle is the file counted was compared on chromosomes 21 and 22 only.
- `annotations_coordinates/genomic_regions/<region>.bed` (`ud regions-bed`, `stages/regions_bed.py`,
  added 2026-12-17 at the user's request, who gave the folder and the format) are the eleven regions
  of `triplet_coords.chromosome_blocks` as BED3: chromosome (`22`, not `chr22`), start, stop, 0-based
  and half-open, no header, no strand, chromosomes 1-22, X and Y in the order of their names as text
  (`sort -k1,1 -k2,2n`). They are the masked regions, not the `--ref_coords` tables of
  `genic_coordinates/`, `intergenic_coordinates/` and `rna_coordinates/`, which are the windows given
  to `eti` before masking and are not converted. The stretches of `N` are cut out
  (`triplet_counts.split_at_unknown`), so a file holds the bases `ud human-triplets` counted, and
  rows that touch (cds, utr5 and utr3 blocks of different strands) are one row, so a file can have
  fewer rows than `n_blocks`. The command writes nothing unless every chromosome gives the
  `n_blocks` and `length` of its `human_triplets/chrm<chr>.csv` (Y has none), so running
  `ud human-triplets` again means running it again. Written 2026-12-17: 10,502,126 rows and
  2,937,639,113 bases in all, no base in two files; on chromosomes 1-22 the bases of the nine
  regions are `length_perregion_UTwholegenome.csv`. They are the annotated regions of the Human
  genome, not the positions in a filtered alignment. Nothing reads them yet.
- The count table of 2026-12-08 of chromosome 22 (`human_triplets_sitesin_trinucmodel/chrm22.csv`,
  no gap-flank label) was written again on 2026-12-09, after the committed `_sitesin_trinucmodel`
  tables: its intronsAR row differs (5,739,546 positions, 6,063,825 in the committed table), so
  the committed tables, 4.98 included, are not what that folder gives. Nothing reads the folder
  any more. Its cds rows are the cds rows of the new tables on chromosomes 21 and 22.
- `intergenic_RNA` (`rna_coords.py`, `scripts/download/by_chromosome/intergenic_RNA.sh`, added 2026-12-14) is a
  region of stages 3, 4 and 5 since 2026-12-16 (user's decision of that day: the constraint first)
  and of the whole-genome U_T since 2026-12-17 (user's request): it is in `regions.REGIONS`,
  `NONCDS_REGIONS`, `COORDINATE_NAMED_REGIONS` and so `CONSTRAINT_REGIONS`, and in
  `CONSTRAINT_REGION_LABELS`, which notebook 02 draws and both U_T take their regions from (the
  U_T on the sites in the trinucleotide model since it reads the gap-flank alignments,
  2026-12-17; its rows of 2026-12-08 hold eight regions). So `ud constraint` and both
  `ud mutability` write nine regions, as do the U_obs tables. The plan of 2026-12-15
  ("Plan to make `intergenic_RNA` a region") was taken off `docs/todo.md` on 2026-12-17, done; it
  is in git (`git show ad30b41:docs/todo.md`). Stage 3 was
  run on the class on 2026-12-16 (job 25069135, chromosomes 1-22 and X, both models; the Y task
  fails, no fragment is kept): on chromosomes 1-22, 210,545,411 columns (singlent) and 206,351,046
  (trinuc); 7,828 of 32,673 fragments skipped (5,889 with a species missing, 1,939 with several
  records of one), holding 45,012,283 unmasked Human bases, 43% of them on chromosomes 9, 7 and 1.
  Stages 4 and 5 were run on it the same day (jobs 25070106 and 25070499; chromosomes 1-22 and X,
  both models), so the six `*_gapflank_6bpomitted.csv` tables hold nine regions since then; the
  rows of the eight earlier regions did not change. Its constraint, mean and SEM over chromosomes
  1-22: 0.110 ± 0.005 (singlent) and 0.100 ± 0.004 (trinuc), between distalIG and proximal3IG, with
  no negative chromosome. All 24 chromosomes are extracted (`intergenic_RNA/alldata_chrm<chr>/`,
  jobs 25047873 and 25049221, finished 2026-12-15; 55.0% of the Human bases masked on chromosomes 1-22,
  counted over every fragment). The wrapper's mask report prints 35% to 50% for them: it divides by the
  unmasked characters, gaps included (`docs/by_chromosome/pipeline_downloaddata.md`). Chromosome 9 holds 30% more Human
  sequence than its table (several Human records per fragment) and Y half of its table. Its rules are the user's decisions: ten gene biotypes, every transcript from
  start to stop (introns and exons, so about 91% of it is lncRNA intron; the first version took exons
  only), pseudogene/TEC/IG/TR exons removed, `allAR_1column.txt` without `--mask_ref`, no intronic RNA
  class.
  Its positions are no longer in proximal5IG, proximal3IG and distalIG: their gap-flank alignments
  and fits are of the raw folders of 2026-12-14, extracted with `RNA_allAR_1column.txt`. The files
  of those three without the gap-flank label still hold them
  (`docs/by_chromosome/pipeline_downloaddata.md`, "Intergenic RNA").
- Stage 3 skips a fragment that does not hold exactly one record of each species (the renaming step
  gives nothing for it) and, since 2026-12-16, `ud filter-noncds` prints how many per region and
  reason, with the unmasked Human bases they hold (`filter_noncds.SKIPPED_REASONS`). A fragment
  where a species has no record counts as that, also when another species has several: only
  "every species has a record and one has more than one" is sequence that an alignment exists for. The count
  follows the renaming step; it does not decide what is kept. `intergenic_RNA` has many fragments
  with several Human records (chromosome 9: 3,074 records in 1,688 fragments).
- `ud methylation-cpg-regions` (`deSenaMethylation/methylation_cpg_regions.py`, added 2026-12-16) lists every
  `CG` of the installed genome, not only the sites of the methylation tables, and gives each the
  region of `triplet_coords.chromosome_blocks` at its C (`region`) and at its G (`region_g`). That
  is the annotated region, not membership of a filtered alignment. It calls `chromosome_blocks`
  itself and does not read `human_triplets/`. `--chrm` is for trials and is refused without
  `--out-dir`. Its summary is written beside the table in `methylation_coordinates/`, not in
  `results/tables/` (user's decision, 2026-12-16).
- There are three methylation values per window and they are not the same number. `ud methylation-windows`
  (T2T-CHM13): methylated reads over reads per sample, then the mean of the samples, only where every
  sample has reads; do not weight its samples by their reads. `ud methylation-grch38-windows` (GRCh38,
  added 2026-12-16 at the user's request) writes two: `methylation_mean_of_cpgs`, the plain mean of the
  per-CpG values of `CpGs_GRCh38_regions_methylation_<samples>.csv` over the CpGs that have one, and
  `methylation_pooled_reads`, all methylated reads of the window and of the samples over all their
  reads. The pooled rule is the user's decision of 2026-12-16 for that table only. Only the windows
  that hold a CpG are written. Do not give one the rule of another.
- Methylated reads are in no site table; `ud methylation-pooled-reads` reads the archive again for
  them and refuses to write unless its reads equal the `reads` column of the lifted site table at
  every site. `ud methylation-grch38-windows` needs its table. Written on 2026-12-16, time point `a`
  only: `methylation_CpGsites_a_GRCh38_pooledreads.csv` (27,763,615 sites; 2,146,706,278 methylated
  reads of 2,930,518,740) and `CpGs_GRCh38_methylation_a_window1000.csv` with both values
  (2,914,375 windows, 2,827,537 with reads). The two commands ran in the session's job, not as
  SLURM jobs: the first needs about 4 GB and 20 minutes, the second 6.2 GB.
- `CpGs_{low,high}methylation_<samples>_windows.csv` (`ud methylation-level-windows`, added
  2026-12-16 at the user's request, who gave the names and the columns) begin with twelve lines
  from `#` that say the threshold and the source; read them with
  `pandas.read_csv(path, comment="#", dtype={"chromosome": str})`. A row is consecutive 1 kb
  windows of `CpGs_GRCh38_methylation_<samples>_window1000.csv` joined, by `methylation_pooled_reads`
  below 0.5 (low) or above it (high). A window at exactly 0.5, without reads or without a CpG is in
  neither table and ends a stretch, so the two do not divide the genome. Written for time point
  `a` only: 92,487 low rows (224,393 windows) and 117,313 high rows (2,600,953 windows).
- Chromosome Y has no filtered alignment in the coordinate-defined classes (every fragment is
  rejected), so stage 4 and `ud quality filter-spscore`/`fit-spscore` are submitted with `--array=1-23`.
  Y is kept in the coordinate tables and the download wrappers and is not used (user's decision,
  2026-12-17): do not take it out of them.
- `ud quality masked-databank` never overwrites: the cogent3 apps write through scinexus `apply_to`,
  which skips every fragment whose output file already exists. To redo it, delete the
  `nonmasked_alldata_chrm<chr>` folders first.
- `.gitignore` ignores `results/` as a whole (since commit 617b24d) and `*.csv` outside the
  archived `output_data/` folders. The tables and figures committed before stay tracked and show
  up as modified when rewritten; a new one (every `*_gapflank_6bpomitted*` table and figure) is
  not tracked and does not appear in `git status`. Whether to add them is the user's to decide.
- `$DATA_HUMCHIMPORANGOR114/annotations_coordinates/methylation_coordinates_UCSC/methbase2_hg38/`
  (added 2026-12-17; the user moved `methylation_coordinates_UCSC/` into `annotations_coordinates/`
  that day, and `scripts/slurm/methbase2_hmr.sh` and `docs/methylation_sources.md` name it there
  since) holds
  the hypomethylated regions of the 161 human sperm methylomes of MethBase2 on hg38, one BED file per
  methylome with its checksum, and `manifest/` (`docs/methylation_sources.md`). It is another data
  set than GSE222340 in `methylation_coordinates/`, and nothing reads it yet. The files are as UCSC
  returns them: `chr` names, 0-based `[start, end)`, and six columns (with the CpG count) in 64 files
  but three (positions only) in 97; do not fill in the missing columns. A region is called per
  methylome by a fitted two-state model (`dnmtools hmr`), not by a fixed methylation level, so it is
  not the rule of `CpGs_lowmethylation_<samples>_windows.csv`. It was downloaded under an exception
  to the no-download rule that the user gave for that task only; running the script again needs the
  user's word. `methbase2_hg38_trial/`, the trial beside it, was deleted on 2026-12-17.
  `allsamples_union.hmr.bed` beside them (2026-12-17, at the user's request) is the union of the 161:
  three columns without a header, `chr` names in text order, 120,984 regions and 438,483,930 bases.
  It is every base in a region of at least one methylome, so the most inclusive set, and it is made by
  `bedtools merge` alone (`STEP=union` of the wrapper, which refuses to replace it).
- `annotations_coordinates/genomic_regions_and_methylation/<region>_allsamples_union_hmr.bed`
  (2026-12-17, at the user's request, who made the folder) is `bedtools intersect` of each file of
  `ud regions-bed` with that union: the part of the region inside an HMR of at least one methylome,
  BED3 with the names of the region files (`22`), each row inside one row of the region and one HMR.
  `scripts/methylation/regions_hmr_intersect.sh` writes them and
  `genomic_regions_allsamples_union_hmr_summary.tsv` beside them (run from the repo root in `Udenv`,
  33 s, no job; it takes `chr` off the union, leaves chrM out, and refuses to replace a file).
  bedtools gives the HMRs inside one row of a region in no fixed order, so the script sorts its
  output. 438,419,976 of the 438,467,397 bases of the union on chromosomes 1-22, X and Y are in a
  region (the 47,421 others are `N`): 14.9% of the genome's bases, from 7.0% of intronsAR to 73.9%
  of utr5. These are shares of the annotated regions in the most inclusive HMR set, not methylation
  levels and not the sites of a filtered alignment.
