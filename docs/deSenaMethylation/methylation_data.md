# Methylation data (GSE222340)

CpG methylation levels in human sperm, per site, from GEO series GSE222340. The archive was
copied to the cluster on 2026-12-08 and is read by `ud methylation-windows`. This document
records what the files are, what was checked when they arrived, and what that command writes.

## The samples

The series holds 20 whole-genome bisulfite sequencing (WGBS) datasets: 10 individuals, each
sampled at 2 time points separated by 10 to 18 years.

- `D1` to `D10` in a file name is the donor.
- `a` and `b` are the two time points of that donor: `a` is the younger sample and `b` the
  older one. They are not technical replicates.

The paper that deposited the series describes the donors as healthy fertile men and the
tissue as sperm: "Global effects of identity and aging on the human sperm methylome",
https://pmc.ncbi.nlm.nih.gov/articles/PMC10408082. The GEO record is
https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE222340.

## Where it is

```
$DATA_HUMCHIMPORANGOR114/methylation_coordinates/GSE222340_RAW.tar
```

That is `/xdisk/masel/uliseshmc/EstimatingUd/HumChimpOranGor_10_114/methylation_coordinates/GSE222340_RAW.tar`.
The folder is laid out as follows since 2026-12-16 (user's decision: the folder itself holds the
final tables, the archive, the summary and `liftover_data/`; the tables computed on the way to
them are in `intermediate_files/`, moved there that day. `bychromosome/` is of the user's decision
of 2026-12-14):

| In `methylation_coordinates/` | What |
| --- | --- |
| `GSE222340_RAW.tar` | the original data |
| `CpGs_GRCh38_regions_methylation_{ab,a,b}.csv` and `..._summary.csv` | every CpG of the GRCh38 genome with its genomic region and the methylation of those samples, and its counts per chromosome and region (`ud methylation-cpg-regions`, below); the two of time point `a` were written on 2026-12-16, those of `ab` and `b` were not |
| `CpGs_GRCh38_methylation_{ab,a,b}_window<W>.csv` | the methylation of those CpGs per window of W bases on GRCh38, as the mean of the CpGs and as methylated reads over reads (`ud methylation-grch38-windows`, below); the one of time point `a` and 1 kb was written on 2026-12-16 |
| `CpGs_{low,high}methylation_{ab,a,b}_windows.csv` | the stretches of consecutive 1 kb windows of GRCh38 whose methylated reads over reads is below 0.5 (`low`) or above it (`high`): `chromosome`, `start`, `stop`, after first lines from `#` (`ud methylation-level-windows`, below); the two of time point `a` were written on 2026-12-16 |
| `liftover_data/` | the `liftOver` program and the T2T chain file `chm13v2-grch38.chain`, put there by the user for the lift-over to GRCh38; `ud methylation-liftover` adds `methylation_CpGsites_CHM13_unmapped.bed` and `methylation_CpGsites_{ab,a,b}_CHM13_dropped.csv` |
| `intermediate_files/` | the tables below |

| In `methylation_coordinates/intermediate_files/` | What |
| --- | --- |
| `methylation_CpGsites_{ab,a,b}_CHM13.csv` | every CpG site of every chromosome, one table per group of samples: all 20 (`ab`), the ten of time point `a`, the ten of `b` (`ud methylation-cpg-sites`, below) |
| `methylation_CpGsites_{ab,a,b}_GRCh38.csv` | the sites of those tables that lift to GRCh38 (`ud methylation-liftover`, below) |
| `methylation_CpGsites_{ab,a,b}_GRCh38_pooledreads.csv` | methylated reads and reads of the sites on GRCh38, added over the samples (`ud methylation-pooled-reads`, below); the one of time point `a` was written on 2026-12-16, those of `ab` and `b` were not |
| `bychromosome/` | the tables of `ud methylation-windows`, one set per chromosome and window size, and the paper's two files |

`regions.py` has a path helper for each of them. The six tables were written on 2026-12-15 with the
rule of that day ("Value of a CpG site", below). The tables of the earlier rule, one of all 20
samples on each assembly (`methylation_CpGsites_CHM13.csv`, `methylation_CpGsites_GRCh38.csv`) and
their `liftover_data/methylation_CpGsites_CHM13_dropped.csv`, were deleted on 2026-12-16 (user's
decision). Their values are the ones the `ab` tables hold where `samples_with_reads` is 20.

One uncompressed tar archive of 3.3 GB (3,296,675,840 bytes) with 20 gzip files of 163 to
167 MB each. It has not been extracted.

| File | Donor | Time point | Rows |
| --- | --- | --- | --- |
| `GSM6921246_D1a.meth.gz` | D1 | a (younger) | 33,589,126 |
| `GSM6921247_D1b.meth.gz` | D1 | b (older) | 33,585,587 |
| `GSM6921248_D2a.meth.gz` | D2 | a (younger) | 33,580,472 |
| `GSM6921249_D2b.meth.gz` | D2 | b (older) | 33,582,796 |
| `GSM6921250_D3a.meth.gz` | D3 | a (younger) | 33,578,420 |
| `GSM6921251_D3b.meth.gz` | D3 | b (older) | 33,578,982 |
| `GSM6921252_D4a.meth.gz` | D4 | a (younger) | 33,597,511 |
| `GSM6921253_D4b.meth.gz` | D4 | b (older) | 33,588,477 |
| `GSM6921254_D5a.meth.gz` | D5 | a (younger) | 33,576,418 |
| `GSM6921255_D5b.meth.gz` | D5 | b (older) | 33,576,766 |
| `GSM6921256_D6a.meth.gz` | D6 | a (younger) | 33,584,857 |
| `GSM6921257_D6b.meth.gz` | D6 | b (older) | 33,590,237 |
| `GSM6921258_D7a.meth.gz` | D7 | a (younger) | 33,585,186 |
| `GSM6921259_D7b.meth.gz` | D7 | b (older) | 33,584,472 |
| `GSM6921260_D8a.meth.gz` | D8 | a (younger) | 33,583,435 |
| `GSM6921261_D8b.meth.gz` | D8 | b (older) | 33,586,004 |
| `GSM6921262_D9a.meth.gz` | D9 | a (younger) | 33,583,574 |
| `GSM6921263_D9b.meth.gz` | D9 | b (older) | 33,587,682 |
| `GSM6921264_D10a.meth.gz` | D10 | a (younger) | 33,585,333 |
| `GSM6921265_D10b.meth.gz` | D10 | b (older) | 33,575,706 |

The row counts differ between files, the two time points of one donor included, so the
files do not list exactly the same sites. Join them on chromosome and position, not on row
number.

## File format

Tab-separated text, six columns, no header. One row per CpG.

| Column | Content | Example |
| --- | --- | --- |
| 1 | chromosome, UCSC style (`chr1` to `chr22`, `chrX`, `chrY`, `chrM`) | `chr1` |
| 2 | position of the CpG | `1870` |
| 3 | strand | `+` |
| 4 | context | `CpG` |
| 5 | methylation level, the fraction of reads that are methylated (0 to 1) | `0.6` |
| 6 | read depth | `5` |

Measured on `GSM6921246_D1a.meth.gz`, the only file summarised in full:

- Every row has six fields, strand `+` and context `CpG`: each CpG appears once, with the
  reads of both strands combined.
- Mean depth is 8.59 reads per CpG.
- 5,300,073 rows (15.8%) have depth 0. They are written with methylation level 0, which
  means "no data", not "unmethylated". Drop them, or set a minimum depth, before averaging.
- Chromosomes come in text order (`chr1`, `chr10`, `chr11`, ...), not numeric order. Whether
  the rows of a chromosome are sorted by position was not checked beyond the first rows.

## Reading it

Nothing but `tar`, `gzip` and a table reader is needed. A file can be read straight from the
archive without extracting it:

```
tar -xOf $DATA_HUMCHIMPORANGOR114/methylation_coordinates/GSE222340_RAW.tar GSM6921246_D1a.meth.gz | zcat | head
```

Or in Python (`Udenv`):

```python
import tarfile

import pandas

from estimating_ud import config, regions

columns = ["chrom", "pos", "strand", "context", "meth", "depth"]
with tarfile.open(regions.methylation_archive(config.data_root())) as archive:
    member = archive.extractfile("GSM6921246_D1a.meth.gz")
    table = pandas.read_csv(member, sep="\t", names=columns, compression="gzip")
```

This was tested on the first rows only. One file is about 33.6 million rows, so reading it
whole needs memory that has not been measured: pass `chunksize` to read it in pieces. Run it
in a SLURM job, not on a login node.

## Methylation per genomic window

```
ud methylation-windows --chrm 22 [--window 10000] [--window 5000 ...]
ud methylation-windows --chrm 22 --window 1 --cpg-windows-only    # the individual CpG sites
scripts/submit.sh scripts/slurm/deSenaMethylation/06_methylation_windows.sh    # every chromosome, 100 kb, 10 kb, 5 kb and 1 kb
```

`--window` can be repeated: the archive is read once for all the sizes. The SLURM wrapper is an
array of 24 tasks, one chromosome each (1-22, X, Y), 8 GB and 1 hour per task; `WINDOWS="..."` in
front of `scripts/submit.sh` gives other sizes. 0.1 kb windows need more memory than that: add
`--mem=32G` after the wrapper's name (see the array job of 2026-12-11 below).

For every sample and every window of the chromosome it computes the weighted average methylation

```
w = sum(n_i) / sum(N_i)
```

over the CpGs of the window, where CpG `i` has `N_i` reads of which `n_i` are methylated. The
value of a group of samples is then the plain mean of their `w`.

- **Methylated reads.** The files hold the level and the depth, not `n_i`, so
  `n_i = round(level x N_i)`. Every row read is checked: the product must be a whole number
  to within the six digits the level is written with, or the run stops.
- **Windows.** `[k x window, (k + 1) x window)` on the positions as the files give them. The
  chromosome is taken to end at the last CpG of any sample, so the last window is shorter and
  is marked `partial_window`.
- **Mean of the samples.** Three groups: `both` (all 20 samples), `a` (the ten younger) and
  `b` (the ten older). Every sample counts the same, whatever its read depth, and a window has
  a value only if every sample of the group has reads in it. This is how the paper's tables
  are made (user's decision, 2026-12-09, so that the two can be compared). Until then a
  `pooled` table added the reads of the samples before dividing, which weights a sample by its
  depth; it is no longer written and its files were deleted.
- **No reads.** A CpG without reads adds nothing. A sample without reads in a window has an
  empty `methylation` there, not 0.
- **Checks that stop the run.** A sample set that is not ten donors with one `a` and one `b`
  each; a row of the chromosome that is not a plus-strand `CpG` row; a position listed twice
  in one sample. Nothing is written unless all 20 samples pass.

It writes three tables per window size to `$DATA_HUMCHIMPORANGOR114/methylation_coordinates/intermediate_files/bychromosome/`:

| File | One row per | Columns besides the window |
| --- | --- | --- |
| `chrm<chr>_window<W>_persample.csv` | sample and window | `sample`, `donor`, `time_point`, `age`, `cpgs_listed`, `cpgs_covered`, `methylated_reads`, `reads`, `methylation` |
| `chrm<chr>_window<W>_mean.csv` | group (`both`, `a`, `b`) and window | `time_point`, `age`, `samples`, `samples_with_reads`, `cpgs_listed`, `cpgs_covered`, `reads`, `methylation` |
| `chrm<chr>_window<W>_samples.csv` | sample | its totals on the chromosome |

`cpgs_listed` counts the positions in the file and `cpgs_covered` those with at least one
read. In the mean table a position counts once however many samples list it, and `reads` is
the sum over the samples of the group.

### Individual CpG sites: `--cpg-windows-only` (added 2026-12-11)

With every window written, sizes below about 100 b are out of reach: 10 b would be 312 million
windows, about 390 GB of per-sample tables. `--cpg-windows-only` writes only the windows where at
least one of the 20 samples lists a CpG, with reads or without, and no per-sample table:

| File | One row per | Columns |
| --- | --- | --- |
| `chrm<chr>_window<W>_mean_cpgwindows.csv` | group (`both`, `a`, `b`) and window that lists a CpG | those of the mean table, and `min_reads` before `methylation` |
| `chrm<chr>_window<W>_samples.csv` | sample | as without the flag |

- The rows are made by the same calculation as the mean table and hold the same values as its
  rows of those windows (tested at 100 b and 10 b). A window that lists no CpG has no value in the
  mean table either, so nothing that has a value is left out.
- With `--window 1` the rows are the individual CpG sites: one per position a sample lists. The
  files have one plus-strand row per CpG, so the two strands are not separate sites.
- `min_reads` is the smallest number of reads a sample of the group has in the window, 0 if one
  has none. It lets sites be chosen by their reads in every sample without computing again.
- The windows are those any of the 20 samples lists, in the three groups alike: the `a` and `b`
  rows also hold windows only a sample of the other time point lists, with `cpgs_listed` 0.
- `WINDOWS="1" CPG_WINDOWS_ONLY=1` in front of `scripts/submit.sh` for the SLURM wrapper, with
  `--mem=24G` after the wrapper's name.

#### Value of a CpG site (user's decision, 2026-12-15)

At the individual CpG sites, `--window 1 --cpg-windows-only`, the value of a group is the plain
mean of its samples that have reads at the site, and it is empty only where none has. This
replaces, for the sites only, the rule of 2026-12-09 that a value needs reads in every sample of
the group, which the window tables keep, as the paper's tables do. The samples still count the
same, whatever their reads.

- Where `samples_with_reads` equals `samples`, the value is the one the earlier rule gave: filter
  on that to get the earlier table back.
- A site read in few samples has a coarse value: with one read in one sample it is 0 or 1. Choose
  sites with `samples_with_reads`, `min_reads` and `reads`.
- Windows written with `--cpg-windows-only` at any other size keep the rule of the windows.

Trial on chromosome 22, 2026-12-15, in a temporary folder (6 minutes, 5.1 GB). Every column but
`methylation` is the same as in the table of 2026-12-11, text for text, and so is every value
that table has (1,770,508 over the three groups).

| Sites of chromosome 22 with a value (of 843,172) | Rule of every sample | Samples with reads | No read in any sample |
| --- | --- | --- | --- |
| all 20 samples (`both`) | 580,276 | 721,382 | 121,790 |
| time point `a` | 594,884 | 712,533 | 130,639 |
| time point `b` | 595,348 | 713,167 | 130,005 |

Of the 376,574 values gained over the three groups, 84,922 are exactly 0 or 1.

Every chromosome, array job 25061595 of 2026-12-15 (24 tasks, 5 to 10 minutes each, 16.6 GB at the
most, chromosome 1), counted in the three tables of `ud methylation-cpg-sites`:

| Sites with (of 33,887,750) | all 20 samples (`ab`) | time point `a` | time point `b` |
| --- | --- | --- | --- |
| a value: reads in a sample of the group | 30,414,343 (89.8%) | 30,074,248 (88.7%) | 30,096,939 (88.8%) |
| reads in every sample of the group | 25,174,233 | 25,966,319 | 25,963,353 |
| reads in some of its samples only | 5,240,110 | 4,107,929 | 4,133,586 |
| no read in any of its samples | 3,473,407 | 3,813,502 | 3,790,811 |
| at least 5 reads in every sample | 15,726,250 | 18,425,235 | 18,619,684 |

- Checked against the table of 2026-12-14 (all 20 samples, earlier rule; deleted on 2026-12-16
  after this check): every column but
  `methylation` is the same, text for text, on all 33,887,750 rows, and so is every one of the
  25,174,233 values it has. The other 5,240,110 values are new.
- In each table a site has a value exactly where `samples_with_reads` is above 0.
- 960,268 of the 5,240,110 new values of the `ab` table (18.3%) are exactly 0 or 1.

The numbers below are those of the tables of 2026-12-11, counted with the earlier rule.

Chromosome 22, sites (2026-12-11): 5 minutes and 5.1 GB, a table of 0.16 GB.

| Sites on chromosome 22 | Number | Share |
| --- | --- | --- |
| Listed by any sample | 843,172 | 100% |
| Reads in all 20 samples | 580,276 | 68.8% |
| At least 5 reads in every sample | 402,612 | 47.7% |
| At least 10 reads in every sample | 29,724 | 3.5% |

Summed into 100 b windows, `reads`, `cpgs_listed` and `cpgs_covered` of the site table equal the
100 b mean table exactly, in the three groups, and its reads equal those of the samples table.
Of the sites with at least 5 reads in every sample 7.5% are below 0.02 and the median is 0.903;
with one read as the threshold, 10.5% and 0.894.

Every chromosome, sites (array job 25032639 of 2026-12-11, 23 tasks, with chromosome 22 above):
6 to 13 minutes each, 19.0 GB at the most (chromosome 1); the 24 site tables hold 6.2 GB.

| Sites on chromosomes 1-22, X and Y | Number | Share |
| --- | --- | --- |
| Listed by any sample | 33,887,750 | 100% |
| Reads in all 20 samples | 25,174,233 | 74.3% |
| At least 5 reads in every sample | 15,726,250 | 46.4% |

Of the sites with at least 5 reads in every sample 8.9% are below 0.02 and 16.8% below 0.5; the
median is 0.893.

### Every CpG site in one table per group: `ud methylation-cpg-sites` (added 2026-12-14, three tables since 2026-12-15)

```
ud methylation-cpg-sites
scripts/submit.sh scripts/slurm/deSenaMethylation/06a_methylation_cpg_sites.sh     # the same, as one job (8 GB, 30 min)
```

Writes three tables to `$DATA_HUMCHIMPORANGOR114/methylation_coordinates/intermediate_files/`, each with every CpG
site of chromosomes 1-22, X and Y (user's decision, 2026-12-15):

| Table | Samples | Rows of the per-chromosome tables |
| --- | --- | --- |
| `methylation_CpGsites_ab_CHM13.csv` | all 20, time points `a` and `b` | `both` |
| `methylation_CpGsites_a_CHM13.csv` | the ten of time point `a`, the younger | `a` |
| `methylation_CpGsites_b_CHM13.csv` | the ten of time point `b`, the older | `b` |

The rows are those of the 24 `chrm<chr>_window1_mean_cpgwindows.csv` tables, copied as text, so it
needs `ud methylation-windows --window 1 --cpg-windows-only` for every chromosome first. The three
list the same sites, those any of the 20 samples lists, in the same order. Nothing is written if
the table of a chromosome is missing, or holds a site with reads and no value (it was written
with the earlier rule).

| Column | Meaning |
| --- | --- |
| `chromosome` | 1-22, X, Y |
| `position` | position of the CpG on T2T-CHM13, as the sample files give it |
| `samples_with_reads` | how many samples of the group (20, or 10) have a read there |
| `min_reads` | the fewest reads a sample of the group has there |
| `reads` | reads summed over the samples of the group |
| `methylation` | mean of the samples of the group that have reads there; empty where none has |

The tables are not filtered by reads: use `samples_with_reads` and `min_reads`.

Job 25061596 of 2026-12-15 (6 minutes, 4.0 GB of memory): 33,887,750 sites in each table, the
same sites in the three, files of 1.20 to 1.23 GB. The counts of sites with a value are in "Value
of a CpG site", above.

### The sites on GRCh38: `ud methylation-liftover` (added 2026-12-14, T2T chain since 2026-12-15)

```
ud methylation-liftover
scripts/submit.sh scripts/slurm/deSenaMethylation/06b_methylation_liftover.sh     # the same, as one job (24 GB, 2 h)
```

Lifts every site of the three `methylation_CpGsites_{ab,a,b}_CHM13.csv` to GRCh38, once (the three
list the same sites, and the command refuses them otherwise), with the `liftOver` program and the
chain file `chm13v2-grch38.chain` (both in `liftover_data/`), and checks each lifted site in the
installed GRCh38 genome (`$DATA_HUMCHIMPORANGOR114/install`). The code is
`deSenaMethylation/methylation_liftover.py`.

The chain file is the one of the T2T consortium (user's decision, 2026-12-15; the user downloaded
it, from the "Liftover resources" of `github.com/marbl/CHM13`). A chain file lists stretches of
T2T-CHM13 and the stretch of GRCh38 each one aligns to. In this one, read on 2026-12-15: 747
chains, each between a chromosome and the chromosome of the same name (1-22, X, Y, no other
sequence), 179 of them inverted. It is built so that no base of either genome is in two chains.
Sequence of T2T-CHM13 with no counterpart at the same place in GRCh38 is therefore not lifted,
rather than sent to a similar copy elsewhere.

1. Each CpG is given to `liftOver` as a two-base interval, its C and its G (`[position,
   position + 2)`, BED, plus strand), named by its row number. The pair is lifted, not the single
   position: where the chain is inverted, the pair lands on the same CpG read from the other
   strand, and the lower coordinate of the lifted pair is the C of the GRCh38 plus strand.
2. `liftOver` runs with its defaults, so both bases must be in one chain. What it does not map is
   kept, each record under `liftOver`'s reason, in
   `liftover_data/methylation_CpGsites_CHM13_unmapped.bed`: `Deleted in new` (neither base is
   aligned), `Partially deleted in new` (one is), `Split in new` (the two are in different chains).
3. A lifted site is dropped, in this order, if it lands outside chromosomes 1-22, X and Y
   (`other_sequence`), if its two bases are no longer adjacent (`not_adjacent`), or if the two
   bases are not `CG` in GRCh38 (`not_cpg_in_grch38`; lower-case, soft-masked bases count as their
   upper case).
4. A site that passed those checks is dropped if another lifted site, kept or not, lands on
   either of its two bases (`collision`).
5. If fewer than 90% of the sites that reach the `CG` check pass it, the command stops and writes
   nothing: that is what positions shifted by one base would look like.

With this chain `other_sequence` and a lift to another chromosome cannot happen, and a collision
should not; the checks stay and their counts should be 0. The values are copied unchanged, to the
last digit, and the table is not filtered by reads. Each file is written under a `.partial` name
and renamed when all four are complete, so a run that stops leaves no half-written table.

| Column of `methylation_CpGsites_{ab,a,b}_GRCh38.csv` | Meaning |
| --- | --- |
| `chromosome` | GRCh38 chromosome: 1-22, X, Y |
| `position` | 0-based position of the C on the GRCh38 plus strand; the G is at `position + 1` |
| `chm13_chromosome`, `chm13_position` | where the site is in the CHM13 table of the same samples |
| `strand` | `-` where the chain is inverted. It needs no correction of the value: the sample files give one value per CpG, both strands together |
| `samples_with_reads`, `min_reads`, `reads`, `methylation` | as in the CHM13 table |

The rows are sorted by GRCh38 chromosome (1-22, X, Y) and position. `[position, position + 2)` is
in the convention of the pipeline's coordinate tables (0-based, half-open). Read the table with
`dtype={"chromosome": str, "chm13_chromosome": str}`: without it pandas may read the names of
chromosomes 1-22 as numbers and those of X and Y as text.

`liftover_data/methylation_CpGsites_{ab,a,b}_CHM13_dropped.csv` have the sites of steps 3 and 4, in the
order of the CHM13 table: `chm13_chromosome`, `chm13_position`, `outcome`, where the pair landed
(`sequence` as `liftOver` names it, `start`, `end`, `strand`) and the four value columns.

`results/tables/deSenaMethylation/methylation_liftover_summary.csv` has one row per CHM13 chromosome and a row `all`:

- `listed`, `lifted`, then what became of the sites: `unmapped`, `other_sequence`, `not_adjacent`,
  `not_cpg_in_grch38`, `collision`, `kept`, which add up to `listed`;
- one `unmapped_<reason>` column per reason of `liftOver`;
- among the kept, `kept_on_another_chromosome` and `kept_on_minus_strand`;
- `cg_share`, the share that is `CG` in GRCh38 among the sites that reached that check
  (`not_cpg_in_grch38`, `collision` and `kept`), and the same for each strand:
  `cg_share_plus_strand`, `cg_share_minus_strand`, with the counts `minus_strand_checked` and
  `minus_strand_cg`.

#### Every chromosome, job 25061597 of 2026-12-15

The three tables in one run: 16 minutes, 16.1 GB of memory at its peak, no error; files of 1.43 to
1.46 GB. Which sites are kept does not depend on the values, so the counts below are also those of
job 25059767 of the same day, which lifted the one table of the earlier rule (its three files
were deleted on 2026-12-16).

| | Sites | Share of the 33,887,750 |
| --- | --- | --- |
| not mapped by `liftOver` (5,702,789 `Deleted in new`, 8,257 `Partially deleted in new`, 3 `Split in new`) | 5,711,049 | 16.85% |
| lifted to another sequence or chromosome | 0 | 0% |
| the two bases not adjacent in GRCh38 | 7,799 | 0.02% |
| not `CG` in GRCh38 | 405,287 | 1.20% |
| another site on one of its two bases | 0 | 0% |
| kept | 27,763,615 | 81.93% |

- Checked: the six outcomes add up to the sites listed on every chromosome; the table has
  27,763,615 rows, every one on the chromosome it has on CHM13, in strictly increasing order of
  chromosome and position, so no position is there twice; the dropped file has 413,086 rows.
- 98.56% of the sites that reached the check are `CG` in GRCh38, between 98.18% (chromosome 4)
  and 99.12% (Y) by chromosome. By strand: 98.57% on the plus strand and 97.82% of the 220,419
  sites in inverted chains. In inverted chains the share is under 96% on four chromosomes: 4
  (53 of 65 sites), 22 (94.1%), 20 (94.7%) and 9 (94.9%). Chromosome 19 has no site in one.
- The sites that are not lifted are in the sequence GRCh38 lacks. Kept, by CHM13 chromosome: Y
  22.4%, 21 58.6%, 9 59.4%, 15 62.8%, 16 64.6%, 13 66.8%, 22 68.2%, 1 72.1%, 14 77.5%, and
  between 87.3% and 95.3% on the others.
- The three tables hold the same 27,763,615 sites. Checked against the table of job 25059767:
  every column but `methylation` is the same on all rows, and so is every one of its 24,646,750
  values.

| Sites on GRCh38 with (of 27,763,615) | all 20 samples (`ab`) | time point `a` | time point `b` |
| --- | --- | --- | --- |
| a value: reads in a sample of the group | 27,526,121 (99.1%) | 27,478,663 (99.0%) | 27,479,936 (99.0%) |
| reads in every sample of the group | 24,646,750 | 25,314,709 | 25,314,559 |
| reads in some of its samples only | 2,879,371 | 2,163,954 | 2,165,377 |
| no read in any of its samples | 237,494 | 284,952 | 283,679 |
| at least 5 reads in every sample | 15,536,281 | 18,167,278 | 18,361,555 |

- Of the 15,726,250 sites with at least 5 reads in every one of the 20 samples, 15,536,281 (98.8%)
  are kept (15,518,021 on chromosomes 1-22). 26,182,779 sites of chromosomes 1-22 have a value in
  the `ab` table, and 202,672 of its 2,879,371 values from some samples only (7.0%) are exactly 0 or 1.

#### Trial on chromosome 22, 2026-12-15

Only the 843,172 sites of CHM13 chromosome 22, written to a temporary folder, not to the data
store (27 seconds, 0.7 GB of memory). Its counts are those of chromosome 22 in the whole run.

| | Sites | Share of the 843,172 |
| --- | --- | --- |
| not mapped by `liftOver` (260,178 `Deleted in new`, 178 `Partially deleted in new`) | 260,356 | 30.9% |
| lifted to another sequence or chromosome | 0 | 0% |
| the two bases not adjacent in GRCh38 | 169 | 0.02% |
| not `CG` in GRCh38 | 7,787 | 0.9% |
| another site on one of its two bases | 0 | 0% |
| kept | 574,860 | 68.2% |

- 98.66% of the sites that reached the check are `CG` in GRCh38, so the positions of the sample
  files are 0-based and point at the C (see "Not yet confirmed").
- By strand: 98.74% on the plus strand, and 94.11% of the 9,279 sites in inverted chains. The
  inverted chains are between 9 and 13 Mb, at 19 Mb and at 21 Mb of CHM13 chromosome 22; 495 of
  their 547 sites that are not `CG` are between 10 and 12 Mb, beside the centromere, and in the
  rest 99.2% are `CG`. A mistake in the coordinates of inverted chains would leave almost none.
- Of the 402,612 sites with at least 5 reads in every sample, 381,242 (94.7%) are kept.

### Every CpG of GRCh38 with its region: `ud methylation-cpg-regions` (added 2026-12-16)

```
ud methylation-cpg-regions [--samples a]
ud methylation-cpg-regions --chrm 22 --out-dir <folder>            # a trial: some chromosomes, written elsewhere
scripts/submit.sh scripts/slurm/deSenaMethylation/06c_methylation_cpg_regions.sh     # the whole table, as one job
```

The code and its tests were written on 2026-12-16, and the table of time point `a` the same day
(job 25068676, below). The tables of `ab` and `b` have not been written.

The tables above start from the sites the sample files list. This one starts from the genome: one
row per CpG of the installed GRCh38 (`$DATA_HUMCHIMPORANGOR114/install`), on chromosomes 1-22, X
and Y, whether the methylation data cover it or not. The code is `deSenaMethylation/methylation_cpg_regions.py`.

- **CpG.** Every `C` followed by `G` on the plus strand, the genome read as the lift-over reads it
  (soft-masked bases count as their upper case). A CpG is the same two bases on both strands, so it
  has one row, at the 0-based position of its C on the plus strand: the convention of
  `methylation_CpGsites_{ab,a,b}_GRCh38.csv`, so the two tables join on `chromosome` and `position`.
- **Region.** The block of `triplet_coords.chromosome_blocks` the position is in: the eleven
  regions the Human annotation divides the chromosome into (cds, utr5, utr3, introns, intronsAR,
  proximal5IG, proximal3IG, distalIG, intergenic_RNA, intergenicAR, other), as the extraction of
  2026-12-14 defines them. It is where the annotation puts the position. It does not say that the
  position is in a filtered alignment or was in a fit.
- **Two regions.** The C and the G are looked up separately (`region`, `region_g`). They differ
  where a region ends between the two bases; the summary counts those CpGs.
- **Methylation.** The four value columns of `methylation_CpGsites_<samples>_GRCh38.csv`
  (`--samples`: `a` by default, `ab` or `b`), copied unchanged, to the last digit. The table is not
  filtered by reads.
- **Checks that stop the run.** A site of the methylation table that is not `CG` in the genome
  (the lift-over kept only such sites, so it would mean another genome or shifted positions); a
  position listed twice or out of order; a site on another sequence than chromosomes 1-22, X, Y;
  regions that do not divide the chromosome. The table and its summary are written under a `.partial` name
  and renamed when both are complete, so a run that stops leaves an earlier table as it was.

| Column of `CpGs_GRCh38_regions_methylation_<samples>.csv` | Meaning |
| --- | --- |
| `chromosome` | 1-22, X, Y |
| `position` | 0-based position of the C on the GRCh38 plus strand; the G is at `position + 1` |
| `region` | region of the C |
| `region_g` | region of the G |
| `in_methylation_table` | 1 if the methylation table lists the CpG, 0 if not |
| `samples_with_reads`, `min_reads`, `reads` | as in the methylation table; empty where it does not list the CpG |
| `methylation` | as in the methylation table; empty where it does not list the CpG, and where it lists it without a read in any sample of the group (`samples_with_reads` 0) |

The rows are sorted by chromosome (1-22, X, Y) and position. Read the table with
`dtype={"chromosome": str}`; the three count columns hold empty cells, so pandas reads them as
decimals unless they are given `dtype="Int64"`.

`CpGs_GRCh38_regions_methylation_<samples>_summary.csv`, written beside the table in
`methylation_coordinates/` and not in `results/tables/` (user's decision, 2026-12-16), has one row
per chromosome and region of the C, and a row per region for chromosome `all`: `cpgs`,
`cpgs_in_methylation_table`, `cpgs_with_value` (a methylation value) and `cpgs_g_in_another_region`.

#### Every chromosome, time point `a`: job 25068676 of 2026-12-16

5 minutes 26 seconds and 6.7 GB of memory at its peak (25 GB allocated), no error. The table is
1.73 GB: 29,401,360 CpGs on chromosomes 1-22, X and Y.

| Region of the C | CpGs | In the methylation table | With a value | G in another region |
| --- | --- | --- | --- | --- |
| cds | 1,098,490 | 1,090,442 | 1,077,829 | 2,437 |
| utr5 | 232,340 | 231,174 | 229,791 | 1,964 |
| utr3 | 290,236 | 286,787 | 284,955 | 803 |
| introns | 5,989,465 | 5,902,214 | 5,871,820 | 34,026 |
| intronsAR | 6,430,523 | 6,320,271 | 6,295,164 | 23,370 |
| proximal5IG | 284,807 | 281,786 | 277,050 | 2,155 |
| proximal3IG | 147,015 | 144,236 | 141,200 | 937 |
| distalIG | 2,244,474 | 2,174,332 | 2,136,582 | 14,878 |
| intergenic_RNA | 2,661,200 | 2,589,586 | 2,548,895 | 15,568 |
| intergenicAR | 7,651,773 | 7,424,572 | 7,352,710 | 24,924 |
| other | 2,371,037 | 1,318,215 | 1,262,667 | 17,855 |
| all | 29,401,360 | 27,763,615 | 27,478,663 | 138,917 |

- The 27,763,615 CpGs in the methylation table are all the sites of
  `methylation_CpGsites_a_GRCh38.csv`, and the 27,478,663 with a value are its sites with a value
  ("The sites on GRCh38", above). Chromosome, position and the four values of those rows are the
  rows of that table text for text, in its order (compared with `cmp`); no CpG outside the table
  has a value; the table has 29,401,360 rows.
- 1,637,745 CpGs of the genome (5.6%) are not in the methylation table: 1,052,822 of them are in
  `other` (44% of its CpGs), against 0.5% to 3.1% of the CpGs of the ten other regions.
- 138,917 CpGs (0.47%) have the C and the G in two regions.
- The rows of chromosome 22 are those of the trial below, byte for byte.
- Not looked into: what `other` holds where its CpGs are missing from the methylation table (the
  sequence T2T-CHM13 and GRCh38 do not share one-to-one is a candidate; not checked).

#### Trial on chromosome 22, 2026-12-16

`ud methylation-cpg-regions --chrm 22 --out-dir <temporary folder>`, time point `a`: 15 seconds and
3.0 GB of memory, a table of 37 MB. Nothing was written to the data store.

| Region of the C | CpGs | In the methylation table | With a value | G in another region |
| --- | --- | --- | --- | --- |
| cds | 31,731 | 30,749 | 30,610 | 63 |
| utr5 | 5,046 | 4,966 | 4,965 | 41 |
| utr3 | 9,478 | 9,362 | 9,362 | 24 |
| introns | 138,668 | 137,005 | 136,782 | 797 |
| intronsAR | 133,186 | 131,465 | 131,343 | 537 |
| proximal5IG | 7,802 | 7,670 | 7,631 | 54 |
| proximal3IG | 4,778 | 4,570 | 4,564 | 21 |
| distalIG | 47,807 | 44,275 | 43,787 | 269 |
| intergenic_RNA | 55,186 | 51,772 | 50,874 | 311 |
| intergenicAR | 121,905 | 112,943 | 112,098 | 451 |
| other | 79,059 | 40,083 | 39,345 | 426 |
| all | 634,646 | 574,860 | 571,361 | 2,994 |

- The 574,860 CpGs in the methylation table are the 574,860 sites the lift-over kept on chromosome
  22: every one is a `CG` of the genome. Their position and four values are the rows of
  `methylation_CpGsites_a_GRCh38.csv` text for text (compared with `cmp`), and no CpG outside the
  table has a value.
- 2,994 CpGs (0.47%) have the C and the G in two regions, most of them at the edge of a repeat
  (intronsAR and introns: 1,008; intergenicAR and intergenic_RNA: 411).

The region is that of the Human annotation alone, while the extraction masks each species from its
own (`docs/todo.md`). `human_triplets/chrm<chr>.csv` is not read: on 2026-12-16 those tables were
still of the ten regions of before, and this command builds the eleven itself.

### Methylated reads of the sites on GRCh38: `ud methylation-pooled-reads` (added 2026-12-16)

```
ud methylation-pooled-reads [--samples a]
ud methylation-pooled-reads --chrm 22 --out-dir <folder>      # a trial: the sites of some chromosomes, written elsewhere
```

No table holds methylated reads: the site tables have the mean of the samples' levels and the
samples' reads added up, and the first cannot be turned into reads. This command reads the sample
files of the archive again, recovers the methylated reads of every row as `ud methylation-windows`
does (`round(level x depth)`, every row checked), and adds methylated reads and reads over the
samples of the group at each site. The code is `deSenaMethylation/methylation_pooled_reads.py`.

- **Place on GRCh38.** A site of a sample file is found by its T2T-CHM13 chromosome and position in
  `methylation_CpGsites_<samples>_GRCh38.csv` (`chm13_chromosome`, `chm13_position`), which gives its
  place on GRCh38. Nothing is lifted again, and a site that table does not hold is left out.
- **The check that stops the run.** The reads added here must equal the `reads` column of that
  table at every site: it is the same sum, made earlier from the same files. A difference means a
  wrong join or other samples, and nothing is written.
- **Other checks.** As for the windows: a row of a chromosome of the sites that is not a
  plus-strand `CpG` row, a level that is not a count of reads, a site listed twice in one file.
- The sample files are read to their end whatever the chromosomes asked, so a trial on one
  chromosome takes as long as reading the ten files.

`methylation_CpGsites_<samples>_GRCh38_pooledreads.csv`, written beside the table of the sites, has
its rows in its order: `chromosome`, `position` (GRCh38, 0-based, the C), `methylated_reads`, `reads`.

Every chromosome, time point `a`, run of 2026-12-16 in the session's job (18 minutes 26 seconds,
3.9 GB of memory; about 2 minutes per sample file; a table of 0.51 GB, 27,763,615 rows): each
sample lists 33.58 to 33.60 million CpGs on chromosomes 1-22, X and Y, about 27.6 million of them
among the lifted sites. The reads equal those of the site table at every one of the 27,763,615
sites, and 27,478,663 sites have reads, the number with a value in that table. 2,146,706,278
methylated reads of 2,930,518,740 (0.7325). The tables of `ab` and `b` have not been written.

Trial on chromosome 22 before it, time point `a`, in a temporary folder (5 minutes 6 seconds, 0.9
GB of memory; the files are read to their end, and the time grows with the sites to place): the ten samples list
835,668 to 836,882 CpGs on the chromosome, 571,628 to 572,027 of them among the 574,860 lifted
sites; the reads equal those of the site table at every one of the 574,860; 571,361 sites have
reads, the number with a value in that table; 50,189,834 methylated reads of 66,434,773 (0.7555).

### Methylation of the CpGs of GRCh38 per window: `ud methylation-grch38-windows` (added 2026-12-16)

```
ud methylation-grch38-windows [--samples a] [--window 1000]
ud methylation-grch38-windows --chrm 22 --pooled-reads <table> --out-dir <folder>    # a trial
```

Reads `CpGs_GRCh38_regions_methylation_<samples>.csv` and
`intermediate_files/methylation_CpGsites_<samples>_GRCh38_pooledreads.csv`, and writes, beside the
first, `CpGs_GRCh38_methylation_<samples>_window<W>.csv`. The code is
`deSenaMethylation/methylation_grch38_windows.py`. It takes seconds and has no SLURM wrapper.

The table has two values per window (user's requests, 2026-12-16: first the average over the CpGs
of a 1 kb window, with its start and stop; then all the methylated reads of the window over all its
reads). They are not the same number:

- **`methylation_mean_of_cpgs`.** The plain mean of the `methylation` of the CpGs of the window
  that have a value, the value of a CpG being the mean of the samples that have reads there. Every
  CpG counts the same, whatever its reads. Empty where no CpG of the window has a value.
- **`methylation_pooled_reads`.** `methylated_reads / reads`: the methylated reads of every CpG of
  the window and of every sample of the group added up, over all their reads. A CpG and a sample
  count by their reads. Empty where the window has no read. This is the pooled rule, which the
  windows of `ud methylation-windows` dropped on 2026-12-09 to match the paper; it is the user's
  decision for this table (2026-12-16) and those windows keep theirs.
- **Neither is the value of `ud methylation-windows`**, which is on T2T-CHM13, divides the
  methylated reads of a window by its reads in each sample, then averages the samples, and needs
  reads in every sample. The three are not to be compared window for window.
- **Windows.** `[start, stop)` on GRCh38, 0-based, `start` a multiple of the window size from 0 on
  each chromosome. A CpG is in the window that holds its C.
- **Windows written.** Those that hold at least one CpG of the genome. A window without a CpG has
  no row, and `stop` is `start` plus the window size also in the last window of a chromosome (the
  table read has no chromosome length).
- **Not filtered by reads.** A CpG enters the mean with a value from one read in one sample.
- **Checks that stop the run.** The table of pooled reads must list exactly the CpGs the first
  table marks as in the methylation table, in its order, with the same reads (the three groups of
  samples list the same sites, so only the reads tell their tables apart).

| Column | Meaning |
| --- | --- |
| `chromosome` | 1-22, X, Y |
| `start`, `stop` | the window, `[start, stop)`, 0-based on the GRCh38 plus strand |
| `cpgs` | CpGs of the genome whose C is in the window |
| `cpgs_with_value` | those with a methylation value |
| `methylation_mean_of_cpgs` | mean of the values of those CpGs; empty where `cpgs_with_value` is 0 |
| `reads` | reads of the CpGs of the window, the samples of the group added up |
| `methylated_reads` | the methylated ones among them |
| `methylation_pooled_reads` | `methylated_reads / reads`; empty where `reads` is 0 |

#### Every chromosome, time point `a`, 1 kb: run of 2026-12-16

In the session's job, after `ud methylation-pooled-reads` (31 seconds, 6.2 GB of memory; a table of
205 MB). It replaced the table written that morning by the first version of the command, whose
columns were `chromosome, start, stop, cpgs, cpgs_with_value, methylation`: the first six columns of
the new table are that table text for text, `methylation` under its new name
`methylation_mean_of_cpgs`.

2,914,375 windows hold the 29,401,360 CpGs of chromosomes 1-22, X and Y, 10.1 per window on
average; 84,997 windows (2.9%) hold one CpG. 2,827,537 windows have reads, and they are the windows
with a mean of CpGs. Over all windows, 2,146,706,278 methylated reads of 2,930,518,740 (0.7325).

| Windows of 1 kb with a CpG | By `methylation_mean_of_cpgs` | By `methylation_pooled_reads` |
| --- | --- | --- |
| no value (no CpG with a value, no read) | 86,838 (2.98%) | 86,838 (2.98%) |
| below 0.5 | 223,111 (7.66%) | 224,393 (7.70%) |
| 0.5 or above | 2,604,426 (89.36%) | 2,603,144 (89.32%) |

The two values differ by 0.0126 on average in the windows that have them (correlation 0.993); they
are more than 0.1 apart in 25,285 windows (0.89%) and on different sides of 0.5 in 14,788 (0.52%).

Checked: `cpgs`, `cpgs_with_value` and the mean of CpGs computed again with `awk` from the table of
CpGs (that morning: same counts, the mean to nine decimals); `reads` and `methylated_reads` of
every window with reads computed again with `awk` from the table of pooled reads (identical); the
pooled value is `methylated_reads / reads` in every window; the rows of chromosome 22 are those of
the trial below. In 379,045 windows with a value some CpG has none, so their mean rests on fewer
CpGs than `cpgs`; 7,808 windows hold a site of the methylation table and no read.

#### Trial of the two values on chromosome 22, 2026-12-16

With the trial table of pooled reads above, written to a temporary folder (10 seconds, 2.7 GB):
39,101 windows, 35,735 with reads, which are the windows with a mean of CpGs. The first six columns
are the chromosome 22 rows of the table of that morning, text for text.

| Windows of chromosome 22 by `methylation_pooled_reads` | Number | Share |
| --- | --- | --- |
| no read | 3,366 | 8.61% |
| below 0.5 | 3,813 | 9.75% |
| 0.5 or above | 31,922 | 81.64% |

The two values differ by 0.0089 on average in the windows that have them (correlation 0.996); they
are more than 0.1 apart in 299 windows (0.84%) and on different sides of 0.5 in 160 (0.45%).

### Stretches of low and of high methylation on GRCh38: `ud methylation-level-windows` (added 2026-12-16)

```
ud methylation-level-windows [--samples a] [--window 1000] [--threshold 0.5]
ud methylation-level-windows --out-dir <folder>    # a trial
```

Reads the `methylation_pooled_reads` column of `CpGs_GRCh38_methylation_<samples>_window<W>.csv` and
writes, beside it, `CpGs_lowmethylation_<samples>_windows.csv` and
`CpGs_highmethylation_<samples>_windows.csv` (user's request, 2026-12-16: the names, the columns
`chromosome`, `start`, `stop`, and the first lines). The code is
`deSenaMethylation/methylation_level_windows.py`. It takes 5 seconds and 0.7 GB and has no SLURM wrapper.

- **Low and high.** A window is low when its value is lower than the threshold (0.5) and high when
  it is higher. A window at exactly the threshold is in neither table (2,191 windows of time point
  `a`). The counts "0.5 or above" earlier in this document include them; the high table does not.
- **Joined windows.** Consecutive windows of one level are one row: same chromosome, and each
  starts where the one before stops. A row is `[start, stop)`, 0-based on GRCh38, a whole number of
  windows long. Rows of one table never touch.
- **What ends a stretch.** A window of the other level, one at the threshold, one without a value
  (no read), and one that is not in the window table (no CpG of the genome). So the two tables do
  not divide the genome, and a gap between two rows is not by itself a stretch of the other level.
- **First lines.** Each file begins with twelve lines that start with `#`: the level and the
  threshold, the file and the column it was computed from, the samples, the window size and that
  the rows are joined windows, what is in no row, the coordinates, how many windows are in how many
  rows, and the date. Then the header `chromosome,start,stop`. Read a file with
  `pandas.read_csv(path, comment="#", dtype={"chromosome": str})`; a reader that does not skip the
  `#` lines takes the first of them for the header.
- **Other values.** With another `--window` or `--threshold` the names end in
  `_window<W>_threshold<T>`, so those tables never replace the ones of 1 kb and 0.5.
- **Checks that stop the run.** The window table must be sorted by chromosome (1-22, X, Y) and
  start, hold each window once, and be of the window size asked; the rows written must hold every
  window of the level once.

#### Time point `a`, 1 kb, threshold 0.5: run of 2026-12-16

In the session's job. Of the 2,914,375 windows of the table, 224,393 are low and 2,600,953 high;
2,191 are at 0.5 and 86,838 have no value.

| Table | Rows | Windows | Windows per row, mean | median | Rows of one window | Longest row |
| --- | --- | --- | --- | --- | --- | --- |
| `CpGs_lowmethylation_a_windows.csv` | 92,487 | 224,393 | 2.4 | 2 | 36,132 | 155 kb (chromosome 3, 90,568,000-90,723,000) |
| `CpGs_highmethylation_a_windows.csv` | 117,313 | 2,600,953 | 22.2 | 13 | 10,480 | 483 kb (chromosome 16, 12,146,000-12,629,000) |

Checked: both tables computed again with `awk` from the window table (identical, row for row), and
identical to a trial written to a temporary folder first.

### The two files of the paper

Both are from the GitHub repository of the paper and are kept in `intermediate_files/bychromosome/` (added
2026-12-09). Neither has read counts.

- `cpg_methylation_100kbp_bins_CHM13.bed`: a bedGraph track named `mean100`. One header line,
  then chromosome, bin start, bin end and one value per 100 kb bin: 31,027 bins over chr1 to
  chr22, chrX, chrY and chrM. The time points are not separated.
- `sample_10kb_bins.txt`: a header of the 20 sample names (`D1a`, `D1b`, ... `D10b`), then one
  row per 10 kb bin named `<chrom>:<start>:<end>:<id>` with one value per sample: 303,009 bins.
  `methylation_windows.paper_sample_means` and `paper_time_point_means` read it.

Bins where at least one of the 20 samples has no read are absent from both files.

### Agreement with the paper, chromosome 22 (2026-12-09)

- **Per sample, 10 kb.** The 20 values of each of the file's 4,772 bins equal the `persample`
  table to within 5e-7, the six digits the file is written with.
- **Mean of the 20 samples, 10 kb.** The `both` rows have a value in the same 4,772 windows
  and equal the mean of the file's 20 columns to within 3e-7.
- **Mean of the 20 samples, 100 kb.** The `both` rows have a value in the same 506 windows as
  the bed file and equal it to within 2e-7.
- The agreement also shows that the paper bins the positions of the sample files as they are,
  from 0, as `ud methylation-windows` does.

### Every chromosome, array job of 2026-12-09

Job 25021256: the 24 tasks completed, 5 to 12 minutes each, 6.4 GB at the most (chromosome 2).
The folder holds 6.2 GB.

- On every chromosome the `both` rows of the 100 kb table have a value in exactly the windows
  of the paper's bed file, and those of the 10 kb table in exactly the windows of the paper's
  10 kb file. The values agree to within 3e-7.
- 5 kb: 623,457 windows, 598,524 with a value for all 20 samples (4.0% left out).
- 1 kb: 3,117,229 windows, 2,829,241 with a value (9.2% left out).

### 0.1 kb windows, array job of 2026-12-11

`WINDOWS="100" scripts/submit.sh scripts/slurm/deSenaMethylation/06_methylation_windows.sh --array=1-21,23-24 --mem=32G`,
job 25032442: the 23 tasks completed, 5 to 14 minutes each, 16.9 GB at the most (chromosome 2).
Chromosome 22 was run on its own before it (6 minutes, 3.3 GB). The 0.1 kb tables hold 39 GB,
5.0 GB of it the mean tables. 12,971,956 windows have a value for all 20 samples, 248,871 of
them on chromosome 22.

### Chromosome 22, run of 2026-12-09

One run for the four sizes took 6 minutes and 1.2 GB.

| Window | Windows | With a value: `both` | `a` | `b` |
| --- | --- | --- | --- | --- |
| 100 kb | 514 | 506 | 506 | 507 |
| 10 kb | 5,133 | 4,772 | 4,801 | 4,811 |
| 5 kb | 10,265 | 9,299 | 9,365 | 9,380 |
| 1 kb | 51,323 | 41,988 | 42,580 | 42,593 |

- The samples list between 835,668 and 836,920 CpGs on the chromosome: they do not hold the
  same sites. Why has not been looked into.
- The first 15 Mb or so differ from the rest: methylation of about 0.2 to 0.4 against 0.8 to
  0.9 further along, on far fewer reads. Nearly all the windows without a value are there.

### Figures

`notebooks/deSenaMethylation/06_methylation_windows.ipynb` only plots; it writes to
`results/figures/deSenaMethylation/`.

| Figure | What it shows |
| --- | --- |
| `methylation_window<W>_chrm22_younger.png`, `..._older.png` (100 kb and 10 kb) | the `a` and `b` rows of the mean table along the chromosome, with the reads per window underneath |
| `fromgithub_methylation_window100000_chrm22.png` | the paper's 100 kb file along the chromosome |
| `fromgithub_methylation_window10000_chrm22_younger.png`, `..._older.png` | the paper's 10 kb file, mean of the ten samples of a time point |
| `methylation_density_chrm22.png`, `methylation_density_allchromosomes.png` | how often each value occurs among the CpG sites with at least 5 reads in every sample, the 100 b windows and the 1 kb windows |
| `methylation_density_cpgsites_chrm22.png`, `methylation_density_cpgsites_allchromosomes.png` | the line of the CpG sites alone |

The density figures are histograms in steps of 0.02 scaled to an area of 1. A window's value
is the mean of the 20 samples. Since 2026-12-11 the figures show three lines, all computed
here (user's decisions of that day): the CpG sites, 100 b (0.1 kb) windows and 1 kb windows.

- **CpG sites.** The `both` rows of the `mean_cpgwindows` tables of windows of 1. A site enters
  only if every one of the 20 samples has at least 5 reads on it (`MIN_READS` in the notebook, on
  the `min_reads` column).
- **100 b and 1 kb windows.** The `both` rows of the mean tables: a window enters if all 20
  samples have reads in it, one read being enough.

The lines are drawn to be read in that order: the sites thick and on top, then 100 b, then 1 kb
dashed. The all-chromosomes figure (1-22, X and Y) draws a line only once the tables of all 24
chromosomes are written, and says so when it leaves one out. The paper's 100 kb and 10 kb files
are no longer in these figures. The two tables below were made for the earlier four sizes
(100 kb, 10 kb, 5 kb and 1 kb): they keep the rows the figures no longer show, and have none for
100 b or the sites.

| | Windows with all 20 samples | Median | Most frequent values | Below 0.5 |
| --- | --- | --- | --- | --- |
| 100 kb, chromosome 22 | 506 | 0.72 | 0.82 to 0.84 | 31% |
| 10 kb, chromosome 22 | 4,772 | 0.83 | 0.88 to 0.90 | 34% |
| 5 kb, chromosome 22 | 9,299 | 0.86 | 0.90 to 0.92 | 32% |
| 1 kb, chromosome 22 | 41,988 | 0.88 | 0.90 to 0.92 | 23% |
| 100 kb, all chromosomes | 31,026 | 0.74 | 0.80 to 0.82 | 11% |
| 10 kb, all chromosomes | 303,007 | 0.85 | 0.88 to 0.90 | 16% |
| 5 kb, all chromosomes | 598,524 | 0.86 | 0.88 to 0.90 | 14% |
| 1 kb, all chromosomes | 2,829,241 | 0.87 | 0.88 to 0.90 | 10% |

Windows left out because at least one of the 20 samples has no read there:

| | Left out | Of them, no sample has reads |
| --- | --- | --- |
| 100 kb, chromosome 22 | 8 of 514 (1.6%) | 0 |
| 10 kb, chromosome 22 | 361 of 5,133 (7.0%) | 37 |
| 5 kb, chromosome 22 | 966 of 10,265 (9.4%) | 169 |
| 1 kb, chromosome 22 | 9,335 of 51,323 (18.2%) | 2,865 |
| 100 kb, all chromosomes (paper's file) | 159 of 31,185 (0.51%) | not counted |
| 10 kb, all chromosomes (paper's file) | 8,732 of 311,739 (2.80%) | not counted |
| 5 kb, all chromosomes | 24,933 of 623,457 (4.0%) | not counted |
| 1 kb, all chromosomes | 287,988 of 3,117,229 (9.2%) | not counted |

The 5 kb and 1 kb counts take each chromosome to end at its last CpG; the paper's files take
its full length, so their totals hold a few more windows.

## Not yet confirmed

Settle these before combining the data with the alignments.

- **Reference assembly.** T2T-CHM13, not the GRCh38 of the Ensembl 114 alignments. The
  paper's bin file is named `CHM13`, ends chromosome 22 at 51,324,926, and its values are
  reproduced from the sample files (above). The paper's methods have not been read for the
  exact version. The positions need a lift-over to GRCh38 before they can be placed on the
  pipeline's regions: `ud methylation-liftover` (above).
- **Position convention.** The layout matches the DNMTools/MethPipe `counts` format, whose
  positions are 0-based. Checked on 2026-12-15 on GRCh38, not on T2T-CHM13 itself (the pipeline
  has no copy of it): 98.66% of the chromosome 22 sites lifted to GRCh38 hold a `C` followed by
  a `G` there, which positions counted from 1 would not give.

## What was checked on 2026-12-08

- The archive lists 20 members whose sizes add up to the size of the archive.
- Each of the 20 files was decompressed in a stream to its end without error and its rows
  counted (the table above).
- `GSM6921246_D1a.meth.gz` was summarised in full: fields per row, strands, contexts, depth,
  and row count and last position per chromosome.
