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
$DATA_HUMCHIMPORANGOR114/GSE222340_RAW.tar
```

That is `/xdisk/masel/uliseshmc/EstimatingUd/HumChimpOranGor_10_114/GSE222340_RAW.tar` (moved
there on 2026-12-09 from the folder above it).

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
tar -xOf $DATA_HUMCHIMPORANGOR114/GSE222340_RAW.tar GSM6921246_D1a.meth.gz | zcat | head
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
scripts/submit.sh scripts/slurm/06_methylation_windows.sh    # every chromosome, 100 kb, 10 kb, 5 kb and 1 kb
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

It writes three tables per window size to `$DATA_HUMCHIMPORANGOR114/methylation_coordinates/`:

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
  `--mem=32G` after the wrapper's name.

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

### The two files of the paper

Both are from the GitHub repository of the paper and are kept in the same folder (added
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

`WINDOWS="100" scripts/submit.sh scripts/slurm/06_methylation_windows.sh --array=1-21,23-24 --mem=32G`,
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

`notebooks/06_methylation_windows.ipynb` only plots; it writes to
`results/figures/methylation_data/`.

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
  pipeline's regions.
- **Position convention.** The layout matches the DNMTools/MethPipe `counts` format, whose
  positions are 0-based. This has not been checked against a reference sequence: confirm
  that the position holds a `C` followed by a `G`.

## What was checked on 2026-12-08

- The archive lists 20 members whose sizes add up to the size of the archive.
- Each of the 20 files was decompressed in a stream to its end without error and its rows
  counted (the table above).
- `GSM6921246_D1a.meth.gz` was summarised in full: fields per row, strands, contexts, depth,
  and row count and last position per chromosome.
