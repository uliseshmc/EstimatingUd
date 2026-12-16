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
  - `rna_coords.py`: where the intergenic RNA class lies (all transcripts, introns and exons, of the
    genes of ten RNA biotypes, outside the protein-coding gene spans, without the exons of pseudogenes,
    TEC and IG/TR genes); `ud rna-coords` writes the tables to `$DATA/rna_coordinates/`.
  - `flank_filter.py`: the filter of the non-cds alignment blocks (stage 3). `filter_block` cuts a
    block into slices that lie more than `flank` columns from every gap, runs `omit_degenerates` on
    each, joins them, and returns the kept columns as stretches too.
  - `oman_model.py`: the Oman et al. 2022 trinucleotide mutability model (64 rates), read by
    `stages/mutability.py`.
  - `blocks_sitesin_trinucmodel.py`: finds, in the raw fragments, the blocks that make up the
    filtered trinucleotide alignments, places them on the genome and checks them against
    `trinucleotide_filtered.fa`; `stages/triplets_sitesin_trinucmodel.py` counts their Human
    trinucleotides (`docs/human_seqtodo_plan.md`, chunk 6).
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

- `ensembl_tui==0.7.10`, `cogent3==2026.12.11`, `scinexus==2026.10.26`, `duckdb==2.0.1` move
  together (upgraded 2026-12-14): 0.7.10 declares `cogent3>=2026.12.11`, `scinexus>=2026.10.26` and
  `duckdb>=2.0`. The earlier `scinexus==2026.9.12` and `duckdb<2` pins were for 0.7.9 and are gone.
  0.7.10 adds `eti alignments --strict_masking` (with `--mask_shadow`, a sequence with none of the
  listed biotypes is masked entirely); `intergenicAR.sh` and `intronsAR.sh` pass it. It is a flag
  (no file), needs `--mask_shadow` and is refused with `--mask_ref`.
- `cogent3-h5seqs==0.9.1` while `ensembl_tui==0.7.10` pins 0.7.3: `pip check` complains; expected.
  Reading the existing `install/` works; writing a new install with 0.9.1 is unverified
  (`docs/pipeline_downloaddata.md`).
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
ud human-seq      --chrm $chr                       # every region of regions.REGIONS (10 with intergenic_RNA; give --region to leave it out) -> human_seq.fa
ud human-triplets --chrm $chr                       # trinucleotide counts of 10 regions on the Human genome
ud fit            --chrm $chr --submodel singlent   # stage 4: fit + pickle, all 10 regions (non-cds: the alignments of --gap-flank, 6)
ud constraint                                       # stage 5: both submodels, chr 1-22 + X, the fits of --gap-flank (6)
ud constraint --neutral quality                     # stage 5 against the quality-aligned intergenicAR (trinuc only; after fit-spscore); no longer used since 2026-12-15
ud mutability                                       # mutation rates, U_T and lengths per region, chr 1-22 (after human-triplets)
ud uobs                                             # U_obs = constraint x U_T, chr 1-22 (still reads the quality-neutral table: to change, see Things that bite)
ud triplets-sitesin-trinucmodel --chrm $chr         # trinucleotide counts of the 8 regions on the filtered trinuc alignment (after stages 1 and 3, trinuc)
ud mutability --sites sitesin_trinucmodel           # the same five tables for U_T on the sites in the trinucleotide model
ud uobs --sites sitesin_trinucmodel                 # its U_obs
ud compare-sites                                    # the two U_T methods side by side (after both ud uobs)
ud methylation-windows --chrm 22 [--window 10000]  # sperm CpG methylation per window (--window repeatable), from $DATA/methylation_coordinates/GSE222340_RAW.tar (docs/methylation_data.md)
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
label. `human-seq` has no motif-length option and writes the full Human sequence, untruncated.
The mutation rates no longer read it: `ud mutability` reads the counts of `ud human-triplets`.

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
default, label `_UTwholegenome`) counts every annotated position of ten regions on the Human genome.
`sitesin_trinucmodel` (label `_sitesin_trinucmodel`) counts only the positions in the filtered
trinucleotide alignments of the eight regions that have a constraint, and rescales so that those
positions average 1.34e-8. Neither writes a file of the other. The two are reported together as
bounds (user's decision, 2026-12-08): `wholegenome` is the upper bound of U_T, since it gives every
annotated position the constraint measured on the filtered ones, and `sitesin_trinucmodel` the lower
bound, since it counts only the positions the constraint was measured on. Do not describe either as
the estimate on its own. Run of 2026-12-08: U_obs 6.32 (upper) and 4.98 (lower).

| Stage | Writes under `$DATA_HUMCHIMPORANGOR114/<region>/chrm<chr>/` |
| --- | --- |
| 1 (cds) | `singlent_filtered.fa` + `_alnstat.txt`, or `trinucleotide_filtered.fa` + `_alnstat.txt` |
| 3 (non-cds) | `singlent_filtered_gapflank_6bpomitted.fa`, `singlent_filtered_alnstat_gapflank_6bpomitted.txt` and `singlent_filtered_stretches_gapflank_6bpomitted.csv` (where the kept columns lie on the genome), or the three `trinucleotide_filtered_*` files |
| human-seq | `human_seq.fa` + `human_seq_alnstat.txt` |
| 4 | non-cds: `sm_output/singlent_lh_gapflank_6bpomitted.pickle` or `sm_output/trinucleotide_lh_gapflank_6bpomitted.pickle`; cds: `sm_output/singlent_lh.pickle` or `sm_output/trinucleotide_lh.pickle` (`trinucleotide`, not `trinuc`) |
| human-triplets | `$DATA_HUMCHIMPORANGOR114/human_triplets/chrm<chr>.csv` |
| triplets-sitesin-trinucmodel | `$DATA_HUMCHIMPORANGOR114/human_triplets_sitesin_trinucmodel/chrm<chr>.csv` |
| 5 | `results/tables/{singlent,trinuc}_ENS_gapflank_6bpomitted.csv`, `_constraint_gapflank_6bpomitted.csv` and `_constraint_mean_sem_gapflank_6bpomitted.csv`; with `--neutral quality` (no longer used), the three trinuc tables with `_qualityneutral_window<W>_qualitythreshold<T>` before the gap-flank label. The tables without the gap-flank label are of the earlier filter and are written by nothing |
| mutability | `results/tables/`: `mutability_motiflength3_UTwholegenome.csv`, `average_mutrates_motiflength3_mean_sem_UTwholegenome.csv`, `UT_perregion_perchromosome_motiflength3_UTwholegenome.csv`, `UT_perregion_motiflength3_UTwholegenome.csv`, `length_perregion_UTwholegenome.csv` |
| uobs | `results/tables/Uobs_perregion_perchromosome_UTwholegenome.csv`, `Uobs_perregion_UTwholegenome.csv`, `Uobs_summary_UTwholegenome.csv` (one row: U_obs and the other totals) |
| mutability, uobs with `--sites sitesin_trinucmodel` | the same eight tables with `_sitesin_trinucmodel` in place of `_UTwholegenome`; the summary has no `sites_constraint_estimate` and no `fraction_of_sites_constraint_estimate` column |
| compare-sites | `results/tables/UT_methods_comparison_sitesin_trinucmodel.csv` |
| methylation-windows | `$DATA_HUMCHIMPORANGOR114/methylation_coordinates/intermediate_files/bychromosome/chrm<chr>_window<W>_{persample,mean,samples}.csv`; with `--cpg-windows-only`, `chrm<chr>_window<W>_{mean_cpgwindows,samples}.csv` |
| methylation-cpg-sites | `$DATA_HUMCHIMPORANGOR114/methylation_coordinates/intermediate_files/methylation_CpGsites_{ab,a,b}_CHM13.csv` |
| methylation-liftover | `$DATA_HUMCHIMPORANGOR114/methylation_coordinates/intermediate_files/methylation_CpGsites_{ab,a,b}_GRCh38.csv`, `methylation_coordinates/liftover_data/methylation_CpGsites_CHM13_unmapped.bed`, `methylation_coordinates/liftover_data/methylation_CpGsites_{ab,a,b}_CHM13_dropped.csv`, `results/tables/methylation_liftover_summary.csv` |
| methylation-cpg-regions | `$DATA_HUMCHIMPORANGOR114/methylation_coordinates/CpGs_GRCh38_regions_methylation_<samples>.csv` and, beside it, `CpGs_GRCh38_regions_methylation_<samples>_summary.csv` (user's decision, 2026-12-16: the summary is kept with the methylation data, not in `results/tables/`) |
| methylation-pooled-reads | `$DATA_HUMCHIMPORANGOR114/methylation_coordinates/intermediate_files/methylation_CpGsites_<samples>_GRCh38_pooledreads.csv` |
| methylation-grch38-windows | `$DATA_HUMCHIMPORANGOR114/methylation_coordinates/CpGs_GRCh38_methylation_<samples>_window<W>.csv` |
| methylation-level-windows | `$DATA_HUMCHIMPORANGOR114/methylation_coordinates/CpGs_lowmethylation_<samples>_windows.csv` and `CpGs_highmethylation_<samples>_windows.csv`; with another window or threshold, `_window<W>_threshold<T>` at the end of the names |
| quality | `nonmasked_alldata_chrm<chr>/`, `singlent_nomasked.fa`, `quality_aligned_chrm<chr>/trinucleotide_filtered_window<W>_qualitythreshold<T>.fa`, `sm_output/trinucleotide_lh_window<W>_qualitythreshold<T>.pickle`; `ens-spscore` writes `results/tables/trinuc_ENS_spscore_window<W>_qualitythreshold<T>.csv` |

Keep the raw `eti` output in `<region>/alldata_chrm<chr>/`. It is not only the input of stages 1-3 and
`human-seq`: `ud triplets-sitesin-trinucmodel` (`docs/human_seqtodo_plan.md`, chunk 6) reads the
fragments again to find the blocks of the filtered alignments, and aligns every cds gene again.

### Tables, then notebooks

Every table is written by a `ud` command and the notebooks only plot. There is no notebook 01 (the
intergenic coordinate tables come from `ud intergenic-coords`) and no notebook 03 (its calculation
is `ud mutability`).

1. `ud constraint` -> `02_summarystats_constraint.ipynb` (`constraint_by_region_gapflank_6bpomitted.png`;
   `FLANK` in its first code cell). Both series read the mean/SEM tables of the gap flank
   (`{singlent,trinuc}_constraint_mean_sem_gapflank_6bpomitted.csv`), measured against the stage 4
   fit of the flank-filtered intergenicAR, so they differ in the model only. It draws the regions of
   `regions.CONSTRAINT_REGION_LABELS`: the eight of U_obs and `intergenic_RNA`. This is
   not the constraint `ud uobs` reads (item 3).
2. `ud human-triplets` -> `ud mutability` (Oman et al. 2022 trinucleotide mutability, normalised to
   1.34e-8 per site over all ten regions of chromosomes 1-22) -> `04_summarystats_mutability.ipynb`.
3. `ud uobs` (constraint of the quality-neutral table x U_T, per region and chromosome) ->
   `05_Ud_estimation.ipynb` (`proportions_by_region_UTwholegenome.png`,
   `mutrate_by_region_UTwholegenome.png`).
4. `ud triplets-sitesin-trinucmodel` -> `ud mutability --sites sitesin_trinucmodel` -> `ud uobs
   --sites sitesin_trinucmodel` -> `04_summarystats_mutability_sitesin_trinucmodel.ipynb` and
   `05_Ud_estimation_sitesin_trinucmodel.ipynb` (`proportions_by_region_sitesin_trinucmodel.png`,
   `mutrate_by_region_sitesin_trinucmodel.png`). The copies differ from notebooks 04 and 05 in the
   `SITES` value of the first code cell and in the text; change the plotting code in both.

Item 3 describes the code as it is. Since 2026-12-15 the quality-neutral tables are no longer
to be used (user's decision; "Things that bite"): notebook 02 reads the tables of `ud constraint`
(item 1), and `ud uobs` has to be changed to read them, which is not done.

`ud mutability` and `ud uobs` take seconds and read small tables; `ud constraint` loads every fit
(31.5 GB at its peak in the last run alone; submit `05_ens_constraint_tables.sh`, which asks for 40 GB). Notebooks use the `udenv` kernel,
read `results/tables` and write `results/figures` through `config.results_dir`, and are committed
with outputs (nbstripout runs with `--keep-output`; it strips execution counts only).

Five tables in `results/tables/` belong to the earlier method (U_T from `human_seq.fa`, X included)
and are written by nothing any more: `mutability_motiflength3.csv`,
`average_mutrates_motiflength3_mean_sem.csv`, `UT_perregion_motiflength3.csv`,
`length_perregion.csv` and `Uobs_qualityneutral_window60_qualitythreshold0.5.csv`.

`06_methylation_windows.ipynb` plots the mean tables of `ud methylation-windows` and the two files of
the paper (figures in `results/figures/methylation_data/`). It is the one notebook that reads its
tables from the data store, not from `results/tables/` (user's decision, 2026-12-09). A group of
samples gets the plain mean of the samples' weighted averages, only where every sample has reads,
as in the paper's tables; do not weight the samples by their reads (user's decision, 2026-12-09).
The individual CpG sites (`--window 1 --cpg-windows-only`) are the exception since 2026-12-15 (user's
decision): there a group's value is the plain mean of its samples that have reads, empty only where
none has. Do not give the window tables that rule, and do not filter the site tables by reads.
The positions of the methylation files are on T2T-CHM13, not GRCh38 (`docs/methylation_data.md`).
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

Submit from the repo root: `scripts/submit.sh scripts/slurm/04_fit.sh`. Stage 5 is
`05_ens_constraint_tables.sh` (one job, not an array); put `NEUTRAL=quality` in front of
`scripts/submit.sh` for the quality-neutral tables. To limit stage 3, `human-seq` or
stage 4 to some regions, pass a repeatable `--region` to the command, or put
`REGIONS="utr5 utr3 introns"` in front of `scripts/submit.sh` for wrappers 03, 03b and 04.
Wrappers 03, 04 and 05 use the default gap flank (6); `GAP_FLANK=<columns>` in front of
`scripts/submit.sh` gives another, and must be the same for the three. The cds fits do not depend on
the flank: after filtering again, fit the nine non-cds regions alone (the `REGIONS` line in `04_fit.sh`).
`03d_triplets_sitesin_trinucmodel.sh` is `--array=1-22` (no X, no Y; 8 GB, 2 h).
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

- **cds files split sequence names on `-`, every other region splits on `:`.** Using the wrong renamer
  silently drops every sequence, because each renamer ends with `take_seqs` on the renamed set.
- `stages/align_cds.py` pins `numpy.seterr(divide="ignore")` on purpose: cogent3 submodules disagree
  on the numpy error state at import time and `progressive_align` legitimately takes `log(0)`.
- `estimating_ud/__init__.py` imports `models` so the two trinuc models are registered; registration
  is guarded, so a reload does not raise.
- The mean/SEM constraint tables and U_obs share one rule, `constraint.used_constraint`: chromosomes
  1-22, a negative constraint counted as 0 (under the gap flank: distalIG on chromosome 22 in both
  models and intronsAR on chromosome 16 in singlent; under the earlier filter, intronsAR on
  chromosomes 8 and 16). The ENS and
  constraint tables keep X and the values as computed. Change the rule there, not in a notebook.
- **The quality-aligned intergenicAR is no longer the neutral reference** (user's decision,
  2026-12-15): the constraint and U_obs are to be measured against the stage 4 intergenicAR fit
  (`ud constraint`, `--neutral main`), for both models. The code had not followed on that day:
  `ud uobs` still reads the quality-neutral table (`uobs.NEUTRAL = "quality"`), and every
  committed U_obs table, the 6.32 and 4.98 above included, is of the quality neutral. Notebook 02
  followed on 2026-12-15 (the gap-flank tables of `ud constraint`). Do not submit `ud quality` or
  `ud constraint --neutral quality` for a result, and do not describe a quality-neutral number as
  the current estimate (`docs/todo.md`, first entry of "Analysis decisions still open").
- **The gap-flank filter reaches the constraint only** (user's decision, 2026-12-15: U_T and U_obs
  under it are deferred, `docs/todo.md`). `ud triplets-sitesin-trinucmodel`, `ud mutability`,
  `ud uobs`, `ud compare-sites` and notebooks 04 and 05 have no `--gap-flank` and still read the
  non-cds files without the label (`trinucleotide_filtered.fa` and the quality-neutral constraint
  table), which are of the earlier filter and which stage 3 can no longer write. Do not combine a
  gap-flank constraint with those U_T tables and call it U_obs. The path helpers of `regions.py`
  take `flank` and give the unlabelled name without it; that default is what those commands rely
  on. Stages 3, 4 and 5 were run with the new filter on 2026-12-15 and 16 (jobs 25060645, 25068238
  and 25068734: the eight non-cds regions, chromosomes 1-22 and X, both models), and on
  `intergenic_RNA` on 2026-12-16 (jobs 25069135, 25070106 and 25070499).
- `flank_filter.filter_block` works the kept columns out twice: `omit_degenerates` per slice, and
  `kept_stretches`, which exists because `omit_degenerates` does not say which columns it kept. It
  raises unless the two agree, so change both together. Ask cogent3 for gaps with
  `get_gap_array(include_ambiguity=False)`: by default `?` counts as a gap and every masked repeat
  would get a flank. A cogent3 `concat` result has no `source`; `filter_block` puts it back.
- The `*_stretches_gapflank_<x>bpomitted.csv` table of stage 3 has no reader yet. A fragment whose
  Human record cannot be placed (a name of another form, or a length that is not the one of its
  name) is filtered all the same and its rows have empty `strand`, `genome_start` and
  `genome_stop`; `ud filter-noncds` prints how many. On chromosome 22 (utr5, utr3, intergenicAR)
  every stretch was placed and its Human bases were the genome at its coordinates.
- `stages/mutability.py` adds with Python's built-in `sum` in a fixed trinucleotide order; that
  reproduces the committed tables to the last digit. Do not replace it with numpy or pandas sums.
- `mutability` and `uobs` take the sites as an argument (`mutability.sites_of("wholegenome")`); there
  is no module-level label. Every table path, count folder and region list comes from it, so `ud
  uobs --sites X` can only read the U_T of `ud mutability --sites X`. Keep it that way: a label that
  only renamed the outputs would let one method's U_T be written under the other's name.
- `ud triplets-sitesin-trinucmodel` writes a table only if its blocks are `trinucleotide_filtered.fa`
  exactly, in the order of the data store (`os.listdir` order, not sorted), in the three species.
  It removes the chromosome's earlier table first, so a run that stops leaves none. A cds gene whose
  Human record is not its annotated coding sequence stops the chromosome. Filtering cds again (stage 1)
  means counting again; the non-cds files it reads are no longer written by stage 3 (the gap-flank
  entry above).
- Comparing mutation rates (about 1e-8) with `numpy.isclose` needs `atol=0`: the default `atol=1e-8`
  makes any two rates "close".
- Stage 5 pads the three stop codons into the trinuc cds motif probabilities (1e-12 pseudocount)
  because `GNC_CpG_ss` has no stop states but the intergenicAR matrix does.
- The `scales["CpG"]` entry in both trinuc models is bound to `omega`, not to the CpG predicate
  (see `docs/todo.md`). Stage 5 never reads the scales, so leave it unless asked.
- `utr5`, `utr3` and `introns` are defined by coordinates (`genic_coords.py`), not by where `?` falls.
  Their raw folders must hold `homo_sapiens-<chr>-<start>-<stop>` fragments; stage 3 and `human-seq`
  refuse the earlier per-gene `introns` download.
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
  36% (proximal5IG) and 24% (proximal3IG) (`docs/pipeline_downloaddata.md`).
- **Only the raw folders of distalIG, proximal5IG, proximal3IG, intergenicAR and intronsAR are of
  the calls of 2026-12-14** (all 24 chromosomes, finished 2026-12-15). Stages 3 to 5 were run on
  them on 2026-12-15 and 16, so every `*_gapflank_6bpomitted*` file and table is of those calls.
  `human-seq` and the quality branch have not been run on them: the files without the gap-flank
  label (filtered alignments, fits and tables), `human_seq.fa`, `nonmasked_alldata_chrm*` and
  `quality_aligned_chrm*` are of the earlier extractions, and `ud triplets-sitesin-trinucmodel` writes nothing for these regions:
  it compares the new fragments with the `trinucleotide_filtered.fa` of the earlier ones. Running
  stage 3 again no longer mends that (it writes the gap-flank files, which the command does not
  read; `docs/todo.md`, "U_T and U_obs under the gap-flank filter"). Check the dates of
  `<region>/chrm<chr>/*_filtered*.fa` against the raw folder before describing a result as
  RNA-masked (`docs/todo.md`).
- **`triplet_coords` follows the extraction of 2026-12-14 since 2026-12-16; the count tables and the
  whole-genome U_T do not** (user's decision, 2026-12-16: the rest of the U_T calculation later).
  It builds eleven regions: proximal5IG, proximal3IG and distalIG without the RNA genes
  (`RNA_allAR_1column.txt`), and `intergenic_RNA` (the `rna_coords` table minus the repeats of
  `allAR_1column.txt`, read on the plus strand like introns). `human_triplets/chrm<chr>.csv` and
  every `_UTwholegenome` table are still of the ten regions of before, and "ten regions" in this
  file describes those tables. Until `ud human-triplets` is run again on every chromosome (it
  overwrites; user's decision, no copy is kept), `ud mutability --sites wholegenome` refuses the
  count tables: ten rows where it expects eleven. After the recount `intergenic_RNA` enters only
  the constant that sets the mean rate, like intergenicAR and `other`, until it is in
  `regions.REGION_LABELS`, and the upper bound no longer pairs with the lower one, which still counts
  the RNA genes inside the three regions (`docs/todo.md`, "Left after `triplet_coords`").
  `build_blocks` takes the RNA genes (`RnaMask`) with no default. Checked 2026-12-16: 314,617,780
  bp of `intergenic_RNA` on chromosomes 1-22 before `N` is cut, as the annotation predicts; on
  chromosomes 21 and 22 the blocks of the six other regions are those of before.
- `intergenic_RNA` (`rna_coords.py`, `scripts/download/intergenic_RNA.sh`, added 2026-12-14) is a
  region of stages 3, 4 and 5 since 2026-12-16, **for its constraint only** (user's decision,
  2026-12-16): it is in `regions.REGIONS`, `NONCDS_REGIONS`, `COORDINATE_NAMED_REGIONS` and so
  `CONSTRAINT_REGIONS`, and in `CONSTRAINT_REGION_LABELS`, which notebook 02 draws. It is not in
  `REGION_LABELS` / `FIGURE_REGIONS`, which stay at the eight regions that have a U_T: `ud mutability`,
  `ud uobs` and notebooks 04 and 05 take their regions from there, and adding it makes them ask for
  a U_T nothing has counted. So `ud constraint` writes nine regions and every U_T and U_obs table
  holds eight; `ud uobs` must not be pointed at a nine-region constraint table before U_T has the
  class (it refuses: the row counts differ). The rest of the plan of 2026-12-15 (it enters U_obs as
  a ninth region) is in `docs/todo.md` ("Plan to make `intergenic_RNA` a region"). Stage 3 was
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
  unmasked characters, gaps included (`docs/pipeline_downloaddata.md`). Chromosome 9 holds 30% more Human
  sequence than its table (several Human records per fragment) and Y half of its table. Its rules are the user's decisions: ten gene biotypes, every transcript from
  start to stop (introns and exons, so about 91% of it is lncRNA intron; the first version took exons
  only), pseudogene/TEC/IG/TR exons removed, `allAR_1column.txt` without `--mask_ref`, no intronic RNA
  class.
  Its positions are no longer in proximal5IG, proximal3IG and distalIG: their gap-flank alignments
  and fits are of the raw folders of 2026-12-14, extracted with `RNA_allAR_1column.txt`. The files
  of those three without the gap-flank label still hold them
  (`docs/pipeline_downloaddata.md`, "Intergenic RNA").
- Stage 3 skips a fragment that does not hold exactly one record of each species (the renaming step
  gives nothing for it) and, since 2026-12-16, `ud filter-noncds` prints how many per region and
  reason, with the unmasked Human bases they hold (`filter_noncds.SKIPPED_REASONS`). A fragment
  where a species has no record counts as that, also when another species has several: only
  "every species has a record and one has more than one" is sequence that an alignment exists for. The count
  follows the renaming step; it does not decide what is kept. `intergenic_RNA` has many fragments
  with several Human records (chromosome 9: 3,074 records in 1,688 fragments).
- `ud methylation-cpg-regions` (`stages/methylation_cpg_regions.py`, added 2026-12-16) lists every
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
- `ud quality masked-databank` never overwrites: the cogent3 apps write through scinexus `apply_to`,
  which skips every fragment whose output file already exists. To redo it, delete the
  `nonmasked_alldata_chrm<chr>` folders first.
- `.gitignore` ignores `*.csv` except under `results/tables/` and the archived `output_data/` folders.
