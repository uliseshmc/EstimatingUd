# EstimatingUd: what the pipeline computes, explained for a new reader

Drafted on 2026-11-23 with an AI assistant from a reading of this repository; check it against the code before citing it.
Sources read: `CLAUDE.md`, `README.md`, `pyproject.toml`, all of `src/estimating_ud/`, the five files in `docs/`,
all wrappers in `scripts/`, notebooks 01 to 05 and the exploratory notebooks, and the tables in `results/tables/`.
It described the working tree of 2026-11-23. Updated on 2026-12-01, also with an AI assistant, for the classes
defined by coordinates (`ud genic-coords`, `ud intergenic-coords`) and the re-run of 2026-11-30; sections 4 to 8
describe that state. Every number below is read from the saved tables.

## 1. The question in one paragraph

Every person is born with several dozen new mutations. Most do nothing; some are harmful. **U_d is the average number
of new harmful (deleterious) mutations per diploid genome per generation.** It cannot be counted directly, because
harmful mutations look like any other mutation when they arise. The pipeline estimates it indirectly from two quantities,
measured separately for each class of genomic region:

1. **How many mutations arrive** in the region each generation (the mutation supply, U_T).
2. **What fraction of them selection removes** over evolutionary time (the constraint, C).

U_d is the sum over regions of C times U_T.

## 2. Pipeline diagram

![EstimatingUd pipeline from Ensembl alignments to U_d](pipeline_diagram.png)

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

**Mutation supply (U_T).** Count every trinucleotide in the Human sequence of the region and weight it by a published
relative mutability for that trinucleotide (Oman et al. 2022, doi:10.1093/gbe/evac032). The weights are then rescaled
so that the average over all sampled sites equals 1.34e-8 mutations per site per generation. Summing over the
region's sites and multiplying by 2 (two genome copies) gives U_T for the region, in mutations per diploid genome
per generation.

**Combination.**

```
U_d = sum over regions r of  C_r * U_T,r
```

`intergenicAR` is the neutral reference, so it has no constraint by definition and adds nothing to the sum.

## 4. The nine region classes

| Name in the code | What it is | How it is sampled |
| --- | --- | --- |
| `cds` | Protein-coding sequence | One-to-one orthologous coding sequences (`eti homologs`), codon-aligned by the pipeline |
| `utr5`, `utr3` | 5' and 3' untranslated regions | Exons of each protein-coding gene's canonical transcript outside its coding sequence, 5' or 3' by gene strand (`ud genic-coords`); repeats masked |
| `introns` | Introns of protein-coding genes | Merged protein-coding gene spans with every exon and all repeats masked (`ud genic-coords`) |
| `intronsAR` | Ancestral repeats inside genes | Gene spans with everything except ancestral repeats masked; a sequence with no ancestral repeat is masked whole |
| `intergenicAR` | Ancestral repeats between genes: **the neutral reference** | All sequence outside protein-coding gene spans (`ud intergenic-coords`), everything except ancestral repeats masked; a sequence with no ancestral repeat is masked whole |
| `proximal5IG`, `proximal3IG` | Intergenic sequence within 3 kb upstream (5') or downstream (3') of a protein-coding gene, by gene strand | `ud intergenic-coords`, RNA genes and repeats masked |
| `distalIG` | The rest of the intergenic sequence | `ud intergenic-coords`, RNA genes and repeats masked |

Genic means protein-coding: non-coding genes (lncRNA, pseudogenes, small RNAs) count as intergenic unless they lie
inside a protein-coding gene span. Since the extraction of 2026-12-14 the RNA genes (lncRNA and the small RNAs, whole
genes with their introns) are masked out of the proximal and distal intergenic regions in each species; pseudogenes are
not, and the RNA genes inside protein-coding genes stay in `introns`. The filtered alignments, fits and tables had not
been made again from that extraction on 2026-12-15 (`docs/pipeline_downloaddata.md`, "The extraction of 2026-12-14"). In gaps shorter than 6 kb there is no distal sequence; the rules are in
`docs/pipeline_downloaddata.md`.

## 5. Step by step

Everything runs per chromosome (1 to 22, X, Y) as SLURM array jobs on Puma, in one micromamba environment (`Udenv`,
Python 3.14, cogent3 2026.12.11). The alignments are terabytes and live outside the repository; every command finds
them through the `DATA_HUMCHIMPORANGOR114` variable (or the repository's `.env` file).

| Step | Command or notebook | What it does | Output | SLURM wrapper (memory / time requested) |
| --- | --- | --- | --- | --- |
| Download | `eti download`, `eti install` | Local copy of Ensembl 114 alignment and annotation | `install/` | run by hand |
| Coordinates | `ud genic-coords`, `ud intergenic-coords` | UTR, gene-span, intergenic, proximal and distal coordinates | `genic_coordinates/*.tsv`, `intergenic_coordinates/*.tsv` | run by hand |
| Region sampling | `eti homologs`, `eti alignments` | One folder of raw fragments per region and chromosome | `<region>/alldata_chrm<chr>/` | `scripts/download/*.sh` (16 GB / 2 days) |
| Stage 1 | `ud align-cds` | Rename species, trim stop codons, codon-align, drop gapped or masked positions | `cds/chrm<chr>/*_filtered.fa` | `01_align_cds.sh` (4 GB / 4 h) |
| Stage 3 | `ud filter-noncds` | Rename and filter the nine non-cds regions, `intergenic_RNA` included since 2026-12-16 (there is no stage 2): since 2026-12-15 nothing is kept within 6 columns of a gap (`--gap-flank`), and gapped or masked positions are dropped | `<region>/chrm<chr>/*_filtered_gapflank_6bpomitted.fa`, its `_alnstat` and `_stretches` files | `03_filter_noncds.sh` (8 GB / 8 h) |
| Human sequence | `ud human-seq` | Human sequence alone, every region of `regions.REGIONS` | `human_seq.fa` | `03b_human_seq.sh` (14 GB / 8 h) |
| Stage 4 | `ud fit` | Fit the substitution models | `sm_output/*_lh_gapflank_6bpomitted.pickle`; cds `sm_output/*_lh.pickle` | `04_fit.sh` (40 GB / 8 h) |
| Human trinucleotides | `ud human-triplets` | Trinucleotide counts of ten regions on the Human genome | `human_triplets/chrm<chr>.csv` | `03c_human_triplets.sh` |
| Stage 5 | `ud constraint` | ENS and constraint, chromosomes 1 to 22 and X; mean and SEM of the constraint over chromosomes 1 to 22, a negative value counted as 0 | `results/tables/*_ENS_gapflank_6bpomitted.csv`, `*_constraint_gapflank_6bpomitted.csv`, `*_constraint_mean_sem_gapflank_6bpomitted.csv` | `05_ens_constraint_tables.sh` (40 GB / 4 h, single job) |
| Stage 5, quality neutral (no longer used since 2026-12-15) | `ud constraint --neutral quality` | The same for the trinucleotide model against the quality-aligned intergenicAR | the three `trinuc_*_qualityneutral_window60_qualitythreshold0.5.csv` | `NEUTRAL=quality` with `05_ens_constraint_tables.sh` |
| Mutability | `ud mutability` | Trinucleotide mutability, rescaling, mutation rate, U_T and length per region, chromosomes 1 to 22 | the five `*_UTwholegenome.csv` tables of `stages/mutability.py` | run by hand (seconds) |
| U_obs | `ud uobs` | C (trinucleotide model, gap flank of 6, `trinuc_constraint_gapflank_6bpomitted.csv`) times U_T per region and chromosome, summed, nine regions | `Uobs_perregion_perchromosome_UTwholegenome_gapflank_6bpomitted.csv`, `Uobs_perregion_UTwholegenome_gapflank_6bpomitted.csv`, `Uobs_summary_UTwholegenome_gapflank_6bpomitted.csv` | run by hand (seconds) |
| Trinucleotides on the filtered alignments | `ud triplets-sitesin-trinucmodel` | Trinucleotide counts of the nine regions on the positions of the filtered trinucleotide alignments (gap flank of 6; cds as stage 1 filters it), chromosomes 1 to 22 | `human_triplets_sitesin_trinucmodel_gapflank_6bpomitted/chrm<chr>.csv` | `03d_triplets_sitesin_trinucmodel.sh` (8 GB / 2 h) |
| Mutability and U_obs on those positions | `ud mutability --sites sitesin_trinucmodel`, `ud uobs --sites sitesin_trinucmodel` | The same calculation on those counts, 1.34e-8 averaged over the nine regions | the eight `*_sitesin_trinucmodel_gapflank_6bpomitted.csv` tables | run by hand (seconds) |
| Comparison | `ud compare-sites` | Number of sites, mutation rate, U_T and U_obs of the two methods | `UT_methods_comparison_sitesin_trinucmodel_gapflank_6bpomitted.csv` | run by hand (seconds) |
| Figures | notebooks 02, 04, 05 and the `_sitesin_trinucmodel` copies of 04 and 05 | Plot the tables; nothing is computed | `results/figures/*.png` | notebook |

Stages 1, 3 and 4 are run in two versions. The **single-nucleotide** version (`singlent`) treats each base independently
and fits cogent3's general non-reversible model (`GN`). The **trinucleotide** version (`trinuc`) uses 64 trinucleotide
states with a separate CpG-deamination rate (`GT_CpG_ss`); for coding sequence it uses a codon model that also estimates
omega, the relative rate of amino-acid-changing substitutions (`GNC_CpG_ss`). Both models are defined in
`src/estimating_ud/models.py`. Notebook 05 uses the trinucleotide constraint.

There is also a **side branch** (`ud quality`, documented in `docs/pipeline_qualityaligned.md`). It asks
whether badly aligned stretches inflate the neutral reference: raw `intergenicAR` fragments are cut into 60-column
windows, windows with a low sum-of-pairs alignment score are discarded, the trinucleotide model is refitted, and its
ENS is compared with the stage 4 fit. From 2026-12-08 that fit was the neutral reference of the constraint behind
U_obs (`ud constraint --neutral quality`); it does not enter the values of section 6. On 2026-12-15 the user decided
not to use it any more: the constraint and U_obs are to be measured against the stage 4 intergenicAR fit, for both
models. Notebook 02 reads the tables of `ud constraint` since 2026-12-15 and `ud uobs` since 2026-12-17
(`trinuc_constraint_gapflank_6bpomitted.csv`). Its place is taken by the gap flank of stage 3: since 2026-12-15
every non-cds region, intergenicAR included, loses the 6 columns on each side of every gap before it is fitted
(`docs/pipeline_filtering.md`), so the regions and the neutral reference go through the same filter. Stages 3 to 5
had not been run with it on that day, and U_T and U_obs do not follow it yet (`docs/todo.md`).
In the run of 2026-12-01 the filter kept 99.4% of the intergenicAR alignment and lowered its Human-branch ENS by
1.6% on average.

## 6. Current output

Note of 2026-12-08: the table and the values of this section are those of the run of 2026-11-30 with
the earlier method (U_T from `human_seq.fa`, chromosomes 1-22 and X, constraint against the stage 4
intergenicAR fit, as computed). They have not been redone. The tables of the method in use since
2026-12-08 are `results/tables/Uobs_perregion_UTwholegenome.csv` and `Uobs_summary_UTwholegenome.csv`
(`ud uobs`): U_T across the whole genome, chromosomes 1-22, constraint against the quality-aligned
intergenicAR with a negative value counted as 0. Their U_obs is 6.32, with U_T = 49.32 over 1.836 Gb.

Note of 2026-12-15: the quality-aligned intergenicAR is no longer to be the neutral reference (user's decision),
so neither the 6.32 nor the 4.98 of the lower bound, below, is the current estimate. The tables of `ud uobs`
have not been written again against the stage 4 fit (`docs/todo.md`, first entry of "Analysis decisions still
open").

Note of 2026-12-17: `ud uobs` reads the constraint of `ud constraint` (trinucleotide model, stage 4 intergenicAR
fit, alignments filtered with a gap flank of 6 columns), and U_T across the whole genome counts the RNA genes
outside the protein-coding gene spans as a ninth region, `intergenic_RNA`, taken out of the three intergenic
regions. The tables are `Uobs_perregion_UTwholegenome_gapflank_6bpomitted.csv` and
`Uobs_summary_UTwholegenome_gapflank_6bpomitted.csv`: U_obs 6.95, with U_T = 49.19 over 1.832 Gb. It is the upper
bound. Its lower bound is U_obs 4.72 (2026-12-17): the second U_T, counted on the gap-flank alignments of the
same nine regions on chromosomes 1-22, is 32.38 over 1.208 Gb, and the constraint is the same table
(`Uobs_summary_sitesin_trinucmodel_gapflank_6bpomitted.csv`). 4.98 is not its pair, and neither number is to be
set beside 6.32: the neutral reference, the filter and the regions all differ.

A second U_T, on the positions of the filtered trinucleotide alignments only (`--sites
sitesin_trinucmodel`, `docs/pipeline_constraint_estimates.md`), is computed beside it. The two are
reported together: U_T across the whole genome is the upper bound of U_T and of U_obs (every
annotated position is given the constraint measured on the filtered ones), and U_T on the sites in
the trinucleotide model is the lower bound (only the positions the constraint was measured on are
counted). In the run of 2026-12-08 (eight regions, the filter without a flank, the quality-neutral
constraint) its U_obs was 4.98, with U_T = 38.26 over 1.428 Gb. The pipeline diagram of section 2
does not show the second one.

These values are read from `results/tables/` as written by `ud constraint` and notebooks 02 to 05 on 2026-11-30,
and recombined exactly as notebook 05 does. `cds` and `intronsAR` were not re-extracted; their fits are from
2026-10-26 and only their constraint changed, through the new neutral reference.
Treat them as the pipeline's current output, not as a final estimate: section 7 lists open issues that affect them.

| Region | Constraint C (trinucleotide, mean of 23 chromosomes) | Human sites (Mb) | U_T | U_d contribution | Share of U_d |
| --- | --- | --- | --- | --- | --- |
| `cds` | 0.622 | 32.3 | 1.20 | 0.75 | 10.4% |
| `utr5` | 0.560 | 3.2 | 0.17 | 0.10 | 1.4% |
| `utr3` | 0.332 | 25.8 | 0.70 | 0.23 | 3.2% |
| `introns` | 0.188 | 619.9 | 16.42 | 3.08 | 43.0% |
| `intronsAR` | 0.097 | 596.8 | 16.39 | 1.59 | 22.2% |
| `proximal5IG` | 0.337 | 20.4 | 0.68 | 0.23 | 3.2% |
| `proximal3IG` | 0.193 | 17.1 | 0.47 | 0.09 | 1.3% |
| `distalIG` | 0.074 | 579.8 | 14.76 | 1.10 | 15.3% |
| **Total** |  | 1895.3 | 50.79 | **7.17** | 100% |

- U_d = **7.17** new deleterious mutations per diploid genome per generation, out of U_T = 50.8 new mutations in the sampled regions.
- The eight regions hold 1.895 Gb of Human sequence, 59.2% of a 3.2 Gb haploid genome (the denominator notebook 05 uses). The estimate covers that part only: `intergenicAR` contributes nothing by construction and the rest of the genome is not sampled.
- `introns`, `intronsAR` and `distalIG` together account for 80.5% of the total. Coding sequence has the highest constraint (0.62) but only 2.4% of the mutation supply.
- As an additional check, not something notebook 05 computes: the single-nucleotide constraint combined with the same U_T gives 7.11.

## 7. What to know before relying on the number

Open items recorded in `docs/todo.md`:

1. **Two definitions of "site".** Constraint is estimated on filtered three-species alignment columns; U_T is computed
   from the unfiltered Human sequence. Notebook 05 multiplies one by the other.
2. **Unweighted averages across chromosomes.** The mutation-rate means give each chromosome equal weight
   regardless of its length; `ud constraint` averages constraint the same way.
3. **The quality-filtered neutral reference** is used for the trinucleotide constraint behind U_obs
   (`ud constraint --neutral quality`, since 2026-12-08) but not for the single-nucleotide model, which has no
   fit of the filtered alignment. Section 6 predates it. Since 2026-12-15 it is no longer to be used for either
   model (user's decision); the code and the tables have not followed (`docs/todo.md`).
4. **Sequence lost in filtering.** Chromosomes 7 and 19 keep the least sequence after stage 3 in every class;
   fragments holding more than one Human record (duplicated alignment blocks, about 1% of the intron sequence)
   are dropped; 0.17% of the aligned gene-region positions are missing from the `introns` extraction (on
   chromosome 22 one gene region that `eti` fails to build; item closed 2026-12-15, the sequence is still missing).
5. **Chromosome Y** has no filtered alignment in the classes defined by coordinates and is not used downstream.
6. **Negative constraint.** intronsAR is slightly negative on chr8 (-0.018) and chr16 (-0.0002), and more so against
   the quality-aligned reference (-0.034 and -0.018). Since 2026-12-08 a negative value counts as 0, per region and
   chromosome, in the mean constraint and in U_obs; why the two are negative is not explained.
7. The scale labelled "CpG" in both trinucleotide models is bound to omega. Stage 5 does not read it, so current
   values are unaffected.

A point noted while reading the code, not tested behaviour: the method attributes every shortfall in substitutions
to purifying selection. Positive selection, or mutation-rate variation that the trinucleotide model does not capture,
would bias C.

Resolved since the first version of this document: the "UTR" classes that were not UTRs (cut at the first or last
masked position), the inconsistent handling of intron alignments with no masked position, and notebook 01's 5'/3'
labels that ignored gene strand and broke for gaps between 5 and 10 kb.

## 8. Where things are

| Path | Content |
| --- | --- |
| `src/estimating_ud/` | The package: `cli.py` (the `ud` command), `stages/` (one module per stage), `genic_coords.py` and `intergenic_coords.py` (region coordinates), `models.py`, `apps.py`, `regions.py` (names and paths), `config.py` (data and results locations) |
| `scripts/download/`, `scripts/slurm/`, `scripts/submit.sh` | SLURM array wrappers; submit from the repository root, for example `scripts/submit.sh scripts/slurm/04_fit.sh` |
| `notebooks/` | 02, 04 and 05 draw the figures from `results/tables/` and compute nothing; `exploratory/` for the alignment-quality work |
| `results/tables/`, `results/figures/` | The only outputs kept in git: tables written by `ud`, figures drawn by the notebooks |
| `docs/` | `pipeline_downloaddata.md`, `pipeline_filtering.md`, `pipeline_constraint_estimates.md`, `pipeline_qualityaligned.md`, `todo.md` |
| `tests/` | pytest suite on synthetic data; no real alignments needed |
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
- **eti:** the command of the `ensembl_tui` package, used to download and sample Ensembl alignments. **ud:** this package's command.
