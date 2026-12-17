# EstimatingUd: what the pipeline computes, explained for a new reader

Drafted on 2026-11-23 with an AI assistant from a reading of this repository; check it against the code before citing it.
Sources read for the first draft: `CLAUDE.md`, `README.md`, `pyproject.toml`, all of `src/estimating_ud/`, the files
in `docs/`, all wrappers in `scripts/`, the notebooks, and the tables in `results/tables/by_chromosome/`. Updated on 2026-12-01
for the classes defined by coordinates, and on 2026-12-17, also with an AI assistant, for the state of that day:
the gap flank of stage 3, the `intergenic_RNA` region, the constraint measured against the stage 4 `intergenicAR`
fit, and the two U_T. Sections 3 to 8 describe that state. Every number below is read from the tables in
`results/tables/by_chromosome/`.

## 1. The question in one paragraph

Every person is born with several dozen new mutations. Most do nothing; some are harmful. **U_d is the average number
of new harmful (deleterious) mutations per diploid genome per generation.** It cannot be counted directly, because
harmful mutations look like any other mutation when they arise. The pipeline estimates it indirectly from two quantities,
measured separately for each class of genomic region:

1. **How many mutations arrive** in the region each generation (the mutation supply, U_T).
2. **What fraction of them selection removes** over evolutionary time (the constraint, C).

U_d is the sum over regions of C times U_T. The tables, and this document from section 5 on, call the computed
sum **U_obs**. It is reported as two numbers, an upper and a lower bound (section 6).

## 2. Pipeline diagram

![EstimatingUd pipeline from Ensembl alignments to U_d](pipeline_diagram.png)

The diagram shows the pipeline as of 2026-12-17. It is drawn by `scripts/pipeline_diagram.py`, which holds the text
of every box: change the script and run it again when a step changes.

## 3. The idea behind each quantity

**Constraint (C).** Compare how fast a region actually changed along the Human lineage with how fast it would have
changed if nothing in it mattered. The "nothing matters" yardstick is intergenic ancestral repeats (`intergenicAR`):
old transposable-element copies lying between genes, assumed to evolve neutrally. If coding sequence shows 60% fewer
substitutions than the yardstick predicts, then roughly 60% of the mutations that hit coding sequence were harmful
enough for selection to remove them.

- The comparison uses three aligned genomes: Human, Chimpanzee and Orangutan. With three species, changes can be
  assigned to the Human branch specifically.
- Raw counts of differences would be biased, because regions differ in base composition and some sequence contexts
  mutate much faster than others (CpG sites in particular). The pipeline therefore fits a **substitution model**, a
  matrix of rates at which each nucleotide (or each trinucleotide) changes into another, by maximum likelihood.
- From a fitted model it computes the **expected number of substitutions (ENS)** on the Human branch. For each region
  it does this twice: with the region's own rates, and with the neutral (`intergenicAR`) rates applied to the region's
  own composition. The second number is what the region would have accumulated without selection.

```
constraint = (ENS_neutral - ENS_region) / ENS_neutral
```

**Mutation supply (U_T).** Count every trinucleotide of the region on the Human genome and weight it by a published
relative mutability for that trinucleotide (Oman et al. 2022, doi:10.1093/gbe/evac032). The weights are then rescaled
so that the average over every counted position equals 1.34e-8 mutations per site per generation. Summing over the
region's positions and multiplying by 2 (two genome copies) gives U_T for the region, in mutations per diploid genome
per generation. Which positions are counted is chosen in two ways, which give two U_T and so the two bounds of
section 6.

**Combination.**

```
U_d = sum over regions r of  C_r * U_T,r
```

`intergenicAR` is the neutral reference, so it has no constraint by definition and adds nothing to the sum. The
pipeline takes the product per region and chromosome, over chromosomes 1 to 22, and adds the products up.

## 4. The ten regions

Nine regions get a constraint and enter U_obs. The tenth, `intergenicAR`, is the neutral reference they are measured against.

| Name in the code | What it is | How it is sampled |
| --- | --- | --- |
| `cds` | Protein-coding sequence | One-to-one orthologous coding sequences (`eti homologs`), codon-aligned by the pipeline |
| `utr5`, `utr3` | 5' and 3' untranslated regions | Exons of each protein-coding gene's canonical transcript outside its coding sequence, 5' or 3' by gene strand (`ud genic-coords`); repeats masked |
| `introns` | Introns of protein-coding genes | Merged protein-coding gene spans with every exon and all repeats masked (`ud genic-coords`) |
| `intronsAR` | Ancestral repeats inside genes | Merged gene spans with everything except ancestral repeats masked; a sequence with no ancestral repeat is masked whole |
| `intergenicAR` | Ancestral repeats between genes: **the neutral reference** | All sequence outside protein-coding gene spans (`ud intergenic-coords`), everything except ancestral repeats masked; a sequence with no ancestral repeat is masked whole |
| `proximal5IG`, `proximal3IG` | Intergenic sequence within 3 kb upstream (5') or downstream (3') of a protein-coding gene, by gene strand | `ud intergenic-coords`, RNA genes and repeats masked |
| `distalIG` | The rest of the intergenic sequence | `ud intergenic-coords`, RNA genes and repeats masked |
| `intergenic_RNA` | RNA genes outside protein-coding gene spans | Every transcript, introns and exons, of the genes of ten RNA biotypes (`ud rna-coords`), without the exons of pseudogenes, TEC and IG/TR genes; repeats masked |

Genic means protein-coding. Since the extraction of 2026-12-14 the RNA genes (lncRNA and the small RNAs, whole
genes with their introns) are masked out of the proximal and distal intergenic regions in each species, and since
2026-12-16 they are a region of their own, `intergenic_RNA`. About 91% of that region is lncRNA intron, so its
constraint is not the constraint of RNA exons. Pseudogenes are masked nowhere, the RNA genes inside protein-coding
genes stay in `introns`, and `intergenicAR` and `intronsAR` keep the RNA sequence that lies in an ancestral repeat.
In gaps shorter than 6 kb between two genes there is no distal sequence; the rules are in
`docs/by_chromosome/pipeline_downloaddata.md`.

## 5. Step by step

Everything runs per chromosome (1 to 22, X, Y) as SLURM array jobs on Puma, in one micromamba environment (`Udenv`,
Python 3.14, cogent3 2026.12.11). The alignments are terabytes and live outside the repository; every command finds
them through the `DATA_HUMCHIMPORANGOR114` variable (or the repository's `.env` file).

| Step | Command or notebook | What it does | Output | SLURM wrapper (memory / time requested) |
| --- | --- | --- | --- | --- |
| Download | `eti download`, `eti install` | Local copy of Ensembl 114 alignment and annotation | `install/` | run by hand |
| Coordinates | `ud genic-coords`, `ud intergenic-coords`, `ud rna-coords` | UTR, gene-span, intergenic (proximal and distal) and intergenic RNA coordinates | `genic_coordinates/*.tsv`, `intergenic_coordinates/*.tsv`, `rna_coordinates/*.tsv` | run by hand |
| Region sampling | `eti homologs`, `eti alignments` | One folder of raw fragments per region and chromosome | `<region>/alldata_chrm<chr>/` | `scripts/download/by_chromosome/*.sh` (16 GB / 2 days) |
| Stage 1 | `ud align-cds` | Rename species, trim stop codons, codon-align, drop gapped or masked positions | `cds/chrm<chr>/*_filtered.fa` | `01_align_cds.sh` (4 GB / 4 h) |
| Stage 3 | `ud filter-noncds` | Rename and filter the nine non-cds regions (there is no stage 2): nothing is kept within 6 columns of a gap (`--gap-flank`), and gapped or masked positions are dropped | `<region>/chrm<chr>/*_filtered_gapflank_6bpomitted.fa`, its `_alnstat` and `_stretches` files | `03_filter_noncds.sh` (8 GB / 8 h) |
| Stage 4 | `ud fit` | Fit the substitution models | `sm_output/*_lh_gapflank_6bpomitted.pickle`; cds `sm_output/*_lh.pickle` | `04_fit.sh` (40 GB / 8 h) |
| Stage 5 | `ud constraint` | ENS and constraint, chromosomes 1 to 22 and X; mean and SEM of the constraint over chromosomes 1 to 22, a negative value counted as 0 | `results/tables/by_chromosome/*_ENS_gapflank_6bpomitted.csv`, `*_constraint_gapflank_6bpomitted.csv`, `*_constraint_mean_sem_gapflank_6bpomitted.csv` | `05_ens_constraint_tables.sh` (40 GB / 4 h, single job) |
| Stage 5, quality neutral (no longer used since 2026-12-15) | `ud constraint --neutral quality` | The same for the trinucleotide model against the quality-aligned intergenicAR | the three `trinuc_*_qualityneutral_window60_qualitythreshold0.5.csv` | `NEUTRAL=quality` with `05_ens_constraint_tables.sh` |
| Human trinucleotides | `ud human-triplets` | Trinucleotide counts on the Human genome of eleven regions: the ten of section 4, as their extraction masks them, and `other`, the rest of the genome | `human_triplets/chrm<chr>.csv` | `03c_human_triplets.sh` (10 GB / 30 min) |
| Mutability | `ud mutability` | Trinucleotide mutability, rescaling, mutation rate, U_T and length per region, chromosomes 1 to 22 | the five `*_UTwholegenome.csv` tables of `by_chromosome/mutability.py` | run by hand (seconds) |
| U_obs | `ud uobs` | C (trinucleotide model, gap flank of 6, `trinuc_constraint_gapflank_6bpomitted.csv`) times U_T per region and chromosome, summed, nine regions | `Uobs_perregion_perchromosome_UTwholegenome_gapflank_6bpomitted.csv`, `Uobs_perregion_UTwholegenome_gapflank_6bpomitted.csv`, `Uobs_summary_UTwholegenome_gapflank_6bpomitted.csv` | run by hand (seconds) |
| Trinucleotides on the filtered alignments | `ud triplets-sitesin-trinucmodel` | Trinucleotide counts of the nine regions on the positions of the filtered trinucleotide alignments (gap flank of 6; cds as stage 1 filters it), chromosomes 1 to 22 | `human_triplets_sitesin_trinucmodel_gapflank_6bpomitted/chrm<chr>.csv` | `03d_triplets_sitesin_trinucmodel.sh` (8 GB / 2 h) |
| Mutability and U_obs on those positions | `ud mutability --sites sitesin_trinucmodel`, `ud uobs --sites sitesin_trinucmodel` | The same calculation on those counts, 1.34e-8 averaged over the nine regions | the eight `*_sitesin_trinucmodel_gapflank_6bpomitted.csv` tables | run by hand (seconds) |
| Comparison | `ud compare-sites` | Number of sites, mutation rate, U_T and U_obs of the two methods | `UT_methods_comparison_sitesin_trinucmodel_gapflank_6bpomitted.csv` | run by hand (seconds) |
| Figures | notebooks 02, 04, 05 and the `_sitesin_trinucmodel` copies of 04 and 05 | Plot the tables; nothing is computed | `results/figures/by_chromosome/*.png` | notebook |

Stages 1, 3 and 4 are run in two versions. The **single-nucleotide** version (`singlent`) treats each base independently
and fits cogent3's general non-reversible model (`GN`). The **trinucleotide** version (`trinuc`) uses 64 trinucleotide
states with a separate CpG-deamination rate (`GT_CpG_ss`); for coding sequence it uses a codon model that also estimates
omega, the relative rate of amino-acid-changing substitutions (`GNC_CpG_ss`). Both models are defined in
`src/estimating_ud/models.py`. U_obs uses the trinucleotide constraint.

The **gap flank** of stage 3 (since 2026-12-15): in every non-cds fragment the 6 alignment columns on each side of
every gap are removed before the region is fitted (`docs/by_chromosome/pipeline_filtering.md`). `intergenicAR` goes through the
same filter, so the regions and the neutral reference are treated alike, and the constraint of both models is
measured against the stage 4 fit of `intergenicAR`. Stages 3 to 5 were run with it on 2026-12-15 and 16. `cds` is
filtered by stage 1 and has no gap flank.

There is also a **side branch** (`ud quality`, `docs/by_chromosome/pipeline_qualityaligned.md`), which is no longer used. It asked
whether badly aligned stretches inflate the neutral reference: raw `intergenicAR` fragments are cut into 60-column
windows, windows with a low sum-of-pairs alignment score are discarded, and the trinucleotide model is refitted. In
its run of 2026-12-01 the filter kept 99.4% of the intergenicAR alignment and lowered its Human-branch ENS by 1.6%
on average. From 2026-12-08 to 2026-12-15 that fit was the neutral reference of the constraint behind U_obs; the gap
flank took its place. The code of the branch is left where it is.

The `ud methylation-*` commands and `ud regions-bed` are not part of the U_obs calculation
(`docs/deSenaMethylation/methylation_data.md`, `CLAUDE.md`).

## 6. Current output

The run of 2026-12-17: trinucleotide model, alignments filtered with a gap flank of 6 columns (`cds` as stage 1
filters it), constraint measured against the stage 4 `intergenicAR` fit, chromosomes 1 to 22, nine regions. U_obs
is reported as a pair of bounds. Neither is the estimate on its own, and no single value between them is given.

- **Upper bound: 6.95.** U_T across the whole genome (`ud mutability`, `ud uobs`). Every annotated position of a
  region on the Human genome is counted, and the positions that are in no filtered alignment (not aligned in the
  three species, masked, or next to a gap) are given the constraint measured on the others.
- **Lower bound: 4.72.** U_T on the sites in the trinucleotide model (`--sites sitesin_trinucmodel`). Only the
  positions of the filtered alignments, the ones the constraint was measured on, are counted. The others add nothing.

Both use the same constraint table.

| Region | Constraint C (mean ± SEM, chromosomes 1 to 22) | Positions, upper (Mb) | U_T, upper | U_obs, upper | Positions, lower (Mb) | U_T, lower | U_obs, lower |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `cds` | 0.617 ± 0.008 | 32.4 | 1.21 | 0.75 | 27.4 | 1.02 | 0.63 |
| `utr5` | 0.564 ± 0.009 | 3.2 | 0.17 | 0.10 | 2.0 | 0.11 | 0.06 |
| `utr3` | 0.334 ± 0.006 | 25.4 | 0.70 | 0.23 | 17.7 | 0.48 | 0.16 |
| `introns` | 0.180 ± 0.008 | 609.3 | 16.18 | 2.91 | 413.0 | 10.85 | 1.95 |
| `intronsAR` | 0.105 ± 0.006 | 541.2 | 14.85 | 1.59 | 348.6 | 9.68 | 1.04 |
| `proximal5IG` | 0.313 ± 0.007 | 11.8 | 0.39 | 0.12 | 7.0 | 0.23 | 0.07 |
| `proximal3IG` | 0.161 ± 0.010 | 12.4 | 0.34 | 0.06 | 7.4 | 0.20 | 0.03 |
| `distalIG` | 0.046 ± 0.004 | 282.1 | 7.21 | 0.34 | 178.9 | 4.53 | 0.21 |
| `intergenic_RNA` | 0.100 ± 0.004 | 314.4 | 8.14 | 0.85 | 206.4 | 5.29 | 0.56 |
| **Total** |  | 1832.2 | 49.19 | **6.95** | 1208.3 | 32.38 | **4.72** |

- U_obs is between **4.72** and **6.95** new deleterious mutations per diploid genome per generation, out of U_T =
  32.38 and 49.19 new mutations in the counted positions.
- The upper bound counts 1,832,178,277 positions, 57.3% of a 3.2 Gb haploid genome; the lower bound 1,208,339,352,
  which is 66.0% of those and 37.8% of the genome. The numbers cover the nine regions only: `intergenicAR` adds
  nothing by construction, and the rest of the genome is not counted.
- The lower bound is 0.68 of the upper one, between 0.59 (`proximal5IG`) and 0.84 (`cds`) per region. The
  difference is in which positions are counted: the mean mutation rate per site is nearly the same in both.
- `introns`, `intronsAR` and `intergenic_RNA` together are 77% of the upper bound and 75% of the lower one. Coding
  sequence has the highest constraint (0.62) and 2.5% of the mutation supply.
- The constraint column is the mean over chromosomes, with a negative value counted as 0 (one case: `distalIG` on
  chromosome 22). U_obs is added up per chromosome, so a row's U_obs is close to C times U_T and not exactly it.

The tables are `Uobs_perregion_UTwholegenome_gapflank_6bpomitted.csv`,
`Uobs_perregion_sitesin_trinucmodel_gapflank_6bpomitted.csv`, their two `Uobs_summary_*` tables,
`trinuc_constraint_mean_sem_gapflank_6bpomitted.csv` and
`UT_methods_comparison_sitesin_trinucmodel_gapflank_6bpomitted.csv` in `results/tables/by_chromosome/`
(`docs/by_chromosome/pipeline_constraint_estimates.md` describes them).

Earlier runs gave other numbers. They cannot be set beside this pair, because the neutral reference, the filter,
the regions or the chromosomes differ:

- **7.17** (2026-11-30): U_T from the Human sequence of the raw fragments, chromosomes 1 to 22 and X, eight regions,
  the filter without a gap flank, constraint against the stage 4 fit with negative values as computed.
- **6.32 and 4.98** (2026-12-08): the first pair of bounds. Eight regions, the filter without a gap flank,
  constraint against the quality-aligned `intergenicAR`.

The tables of those runs are in `results/tables/by_chromosome/using_sps_quality/`.

## 7. What to know before relying on the numbers

How the numbers are made:

1. **Two bounds, not one estimate.** The constraint is estimated on filtered three-species alignment columns, which
   hold 66% of the annotated positions of the nine regions. The upper bound gives the other 34% the same constraint
   and the lower bound gives them none.
2. **A negative constraint counts as 0**, per region and chromosome, in the mean constraint and in U_obs. In the
   current run that is `distalIG` on chromosome 22 in both models and `intronsAR` on chromosome 16 in the
   single-nucleotide model. Why a region comes out below the neutral reference there is not explained.
3. **Chromosomes.** U_T, U_obs and the mean constraint use chromosomes 1 to 22. X is a row of the per-chromosome
   ENS and constraint tables and enters no mean. Y has no filtered alignment in the classes defined by coordinates
   and is not used downstream.
4. **Sequence that never reaches the constraint.** Stage 3 skips a fragment that does not hold exactly one record
   of each species (for `intergenic_RNA`, 7,828 of 32,673 fragments on chromosomes 1 to 22). 0.17% of the aligned
   gene-region positions are missing from the `introns` extraction (on chromosome 22, one gene region that `eti`
   fails to build).

Open items recorded in `docs/todo.md`:

1. **Unweighted averages across chromosomes.** The mutation-rate means give each chromosome equal weight
   regardless of its length; `ud constraint` averages constraint the same way.
2. **The lower bound of `intronsAR` is not counted on a subset of the upper one.** Its alignment holds the
   ancestral repeats inside exons, which across the whole genome belong to other regions: 0.9% to 3.3% of its bases
   on chromosomes 19, 21 and 22. Whether those that lie in annotated coding sequence are also in the `cds`
   alignment has not been looked at.
3. **`intergenic_RNA` holds more Human sequence than its coordinate table on chromosome 9** (30% more) and less on
   chromosomes Y, 19 and 20. Not looked into.
4. **The percentage the download wrappers print** after each extraction is not the masked share of the Human bases.

A point noted while reading the code, not tested behaviour: the method attributes every shortfall in substitutions
to purifying selection. Positive selection, or mutation-rate variation that the trinucleotide model does not capture,
would bias C.

Resolved since the first version of this document: the "UTR" classes that were not UTRs (cut at the first or last
masked position), the inconsistent handling of intron alignments with no masked position, notebook 01's 5'/3'
labels that ignored gene strand and broke for gaps between 5 and 10 kb, the positions of overlapping genes that
`intronsAR` held more than once (it is extracted from the merged gene spans since 2026-12-09), the records with no
ancestral repeat that were left unmasked in the two AR regions (strict masking since 2026-12-14), and the scale
labelled "CpG" in both trinucleotide models, which was bound to omega (fixed 2026-12-17; nothing reads it).

## 8. Where things are

| Path | Content |
| --- | --- |
| `src/estimating_ud/` | The package: `cli.py` (the `ud` command), `by_chromosome/` (one module per stage of the analysis by chromosome), `stages/` (the methylation tables and the BED files of the regions), `fitting.py`, `ens.py` and `mutation.py` (the model fit, the ENS and the mutation rates, which do not depend on the chromosome), `genic_coords.py`, `intergenic_coords.py` and `rna_coords.py` (region coordinates), `flank_filter.py` (the gap flank of stage 3), `triplet_coords.py`, `triplet_counts.py` and `blocks_sitesin_trinucmodel.py` (the positions the two U_T count, and their trinucleotides), `oman_model.py` (trinucleotide mutability), `models.py`, `apps.py`, `regions.py` (names and paths), `config.py` (data and results locations) |
| `scripts/download/`, `scripts/slurm/`, `scripts/submit.sh` | SLURM array wrappers, those of the analysis by chromosome in `scripts/download/by_chromosome/` and `scripts/slurm/by_chromosome/`; submit from the repository root, for example `scripts/submit.sh scripts/slurm/by_chromosome/04_fit.sh` |
| `notebooks/` | In `by_chromosome/`, 02, 04, 05 and the `_sitesin_trinucmodel` copies of 04 and 05 draw the figures from `results/tables/by_chromosome/` and compute nothing; in `deSenaMethylation/`, 06 plots the methylation tables; `exploratory/` for the alignment-quality work |
| `results/tables/`, `results/figures/` | Tables written by `ud`, figures drawn by the notebooks. Those of the analysis by chromosome are in `by_chromosome/` in each, where `using_sps_quality/` holds what was made before the gap-flank filter; `methylation_liftover_summary.csv` and the methylation figures are in `deSenaMethylation/` in each |
| `docs/` | In `by_chromosome/`, this document, `pipeline_downloaddata.md`, `pipeline_filtering.md`, `pipeline_constraint_estimates.md`, `pipeline_qualityaligned.md` and `human_seqtodo_plan.md` (the plan of the two U_T); `deSenaMethylation/methylation_data.md`, `methylation_sources.md`, `todo.md` |
| `tests/` | pytest suite on synthetic data; no real alignments needed. The tests of the stages are in `by_chromosome/` and `deSenaMethylation/` |
| `archive/`, `unmantained_code/` | Earlier generations, kept for reference only |

## 9. Glossary

- **Ancestral repeat (AR):** a transposable-element copy inserted before the species split, generally assumed to evolve without selection.
- **Substitution:** a mutation that became fixed in a lineage and is therefore visible as a difference between species.
- **Substitution model / rate matrix (Q):** the rates at which each nucleotide or trinucleotide changes into each other one, estimated from an alignment and a tree.
- **Non-reversible model:** a model in which the rate A to G need not match the rate G to A, so the direction of change along a branch is informative.
- **CpG deamination:** the fast C to T change at a C followed by a G; the main reason sequence context matters for mutation rate.
- **ENS:** expected number of substitutions on a branch under a fitted model.
- **Constraint:** the fraction of the neutral expectation that is missing in a region.
- **U_T:** total new mutations per diploid genome per generation in a region. **U_d:** the deleterious subset.
- **U_obs:** the name the tables give to the computed sum of C times U_T, the pipeline's value for U_d.
- **Gap flank:** the 6 alignment columns removed on each side of every gap before a non-cds region is fitted.
- **eti:** the command of the `ensembl_tui` package, used to download and sample Ensembl alignments. **ud:** this package's command.
