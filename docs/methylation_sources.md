# MethBase2 hypomethylated regions of human sperm (UCSC)

The hypomethylated regions (HMRs) of the 161 human sperm methylomes of MethBase2 on hg38 (GRCh38),
downloaded on 2026-12-17 through the UCSC Genome Browser REST API. They are meant to define a lowly
methylated class for the germline methylation annotation of the pipeline's regions. This document
records where the files came from, what they are, how MethBase2 calls a region hypomethylated, and
what was checked. The sperm data of GEO series GSE222340 is another data set, described in
`docs/deSenaMethylation/methylation_data.md`.

## Where it is

```
$DATA_HUMCHIMPORANGOR114/annotations_coordinates/methylation_coordinates_UCSC/methbase2_hg38/             136 MB  one file per methylome
$DATA_HUMCHIMPORANGOR114/annotations_coordinates/methylation_coordinates_UCSC/allsamples_union.hmr.bed    2.9 MB  their union (below)
```

| In `methbase2_hg38/` | What |
| --- | --- |
| `hmr/<study>/<experiment>.hmr.bed.gz` | the regions of one methylome, 161 files in 7 study folders |
| `hmr/<study>/<experiment>.hmr.bed.gz.sha256` | the checksum of that file, in the form `sha256sum -c` reads |
| `manifest/tracklist_hg38_2026-12-17.json.gz` | the hg38 track list of the hub as UCSC returned it (31,975 tracks) |
| `manifest/selection.tsv` | the 161 selected tracks: track, study, experiment, sample, labels, the bigBed file UCSC reads, time stamp |
| `manifest/fetched.tsv` | one row per file: records, base pairs, the API URL, UCSC's download time stamp, checksum, requests made |
| `manifest/summary.tsv` | one row per file: number of columns, regions, base pairs, median and mean length, median CpGs, regions on X and Y |
| `manifest/checks.txt` | the checks of 2026-12-17, all passed |
| `logs/requests.tsv` | every request made: time, URL, HTTP status, bytes, seconds |

`methylation_coordinates_UCSC/methbase2_hg38_trial/` (2.6 MB) was the trial of the same day: the
track list, and the files of two methylomes, which are also in `methbase2_hg38/`. It was deleted
on 2026-12-17, after its four files were compared with those of `methbase2_hg38/` (the same bytes).

## The files

BED, gzipped, one region per line, exactly as UCSC returns the records:

- Chromosome names are UCSC's (`chr1`, `chrX`), not the pipeline's (`1`, `X`).
- `[start, end)`, 0-based, on hg38: the convention of the pipeline's coordinate tables.
- Sorted by chromosome (chr1 to chr22, chrX, chrY, chrM) and start. No file holds a region on
  another sequence, two regions that overlap, or a region twice.

A file has six columns or three, as its track has (64 files and 97):

| Columns | Content |
| --- | --- |
| six | chromosome, start, end, a name that is only a label (`HYPO...`), the number of CpGs in the region, a strand that is always `+` and means nothing |
| three | chromosome, start, end |

Nothing was added to the three-column files and nothing dropped from the others. The track list
does not tell the two kinds apart (every track is typed `bigBed`), and neither the MethBase2 README
nor the DNMTools documentation explains the three-column files. The CpG count of their regions is
not in what UCSC serves.

| Study | Methylomes | Columns | Regions |
| --- | --- | --- | --- |
| SRP332277 | 92 | 3 | 8,454,309 |
| SRP304130 | 52 | 6 | 4,085,910 |
| SRP337159 | 8 | 6 | 578,107 |
| SRP007400 | 3 | 3 | 199,885 |
| ERP110208 | 2 | 6 | 167,740 |
| SRP014898 | 2 | 6 | 167,920 |
| SRP074598 | 2 | 3 | 127,240 |
| all | 161 | | 13,781,111 |

Per methylome: 55,467 to 101,859 regions, median 87,302; the mean region length over all files is
2,373 bp. `manifest/summary.tsv` has the numbers of each one.

## The union of the 161 methylomes

`methylation_coordinates_UCSC/allsamples_union.hmr.bed` (written 2026-12-17 at the user's request,
job 25077528) holds every stretch of the genome that lies in a region of at least one of the 161
methylomes. Regions that overlap or touch are one region.

- Three columns, tab-separated, no header: chromosome, start, end. Not gzipped.
- The coordinates of the source files: hg38, UCSC names (`chr1`), 0-based `[start, end)`.
- The chromosomes are in text order (chr1, chr10, chr11, ..., chr2, ...), not the order of the
  source files. Within a chromosome the regions are sorted by start.
- It is made by `bedtools merge` (v2.31.1, the bedtools of `Udenv`) and nothing else:

```
zcat methbase2_hg38/hmr/*/*.hmr.bed.gz | cut -f1-3 | sort -S 1G -k1,1 -k2,2n | bedtools merge -i stdin
```

The sort is needed because `bedtools merge` joins only regions that follow one another in its input.

| | Regions | Bases |
| --- | --- | --- |
| The 161 files together | 13,781,111 | 32,705,521,245 |
| The union | 120,984 | 438,483,930 |

The first row counts a position once for every methylome that has it (about 203 Mb per methylome);
the union counts it once. A base of the union is in a region of 75 of the 161 methylomes on average.
The union is on chr1 to chr22, chrX, chrY and chrM (one region).

A base is in the union if one methylome alone has it in a region, so this is the most inclusive set
the 161 give, a little more than twice a typical methylome. How many methylomes cover each base was
not computed. The union was not checked by a second method.

## How MethBase2 calls a region hypomethylated

Read on 2026-12-17 from the README of the MethBase2 repository (`github.com/smithlabcode/methbase`,
"Methbase v2.0") and from the DNMTools documentation of the `hmr` command
(`dnmtools.readthedocs.io/en/latest/hmr/`).

1. A methylome is shown in the track hub only if its bisulfite conversion rate is at least 0.9 and
   at least 0.7 of its CpG sites are covered by reads (README, all species).
2. The regions "are identified with the `hmr` command in `dnmtools`, which is very similar to the
   tool I wrote for the Molaro (2011) paper" (README).
3. `hmr` reads, for every CpG, the methylated and unmethylated reads, and fits "a 2-state hidden
   Markov model with a beta-binomial emission distribution for each CpG site". It "automatically
   learns the average methylation levels inside and outside the HMRs, and also the average size of
   those HMRs", from the methylome being analysed. No fixed methylation level separates the two
   states: the boundary is fitted per methylome.
4. Covered CpGs more than 1,000 bp apart (`-desert`, the documented default) are put in separate
   regions, whatever their methylation.
5. Candidate regions are filtered after "a shuffling step". The documentation does not describe the
   filter or its cutoff.
6. The README gives a range in which a set of HMRs "makes sense". Human: "between 25K and 110K
   HMRs, with mean size between 750 bp and 4K bp". All 161 methylomes are inside it.

Also from the two pages: the authors like about 10x coverage for confident calls in mammals and say
that with 5 to 8x "most of the HMRs will probably be in the right places"; for mammals the
documentation says to run `hmr` on the symmetric CpG levels. The repository is under the MIT
licence and asks for no particular citation.

Not stated on either page: the DNMTools version and the options MethBase2 runs `hmr` with (so the
1,000 bp above is the default of the documentation, not a confirmed setting), what happens to a
methylome outside the range of point 6, and any table of sample metadata. The hub is organised by
SRA study, and the only description of a sample is the labels of its track (`selection.tsv`).

This is not the rule of the pipeline's own low-methylation table
(`CpGs_lowmethylation_<samples>_windows.csv`, `docs/deSenaMethylation/methylation_data.md`): that one joins 1 kb
windows whose methylated reads over reads is below 0.5, on the pooled samples of GSE222340.

## How it was downloaded

MethBase2 is the public track hub "Methbase" of the UCSC Genome Browser, hub URL
`http://smithlab.usc.edu/trackdata/methylation/hub.txt`. The plan of 2026-12-17 records that direct
requests to `smithlab.usc.edu` returned HTTP 403; nothing was requested from that host here. UCSC's
REST API (`https://api.genome.ucsc.edu`, no key) serves the same bigBed files:

```
/list/tracks?hubUrl=<hub>;genome=hg38;trackLeavesOnly=1                  the track list, once
/getData/track?hubUrl=<hub>;genome=hg38;track=<track>;maxItemsOutput=-1  the regions of one track, whole genome
```

- **Selection.** The tracks of hg38 whose name ends in `_HMR` and whose short label is exactly
  `Sperm`: 161 of the 4,483 HMR tracks (6,902 methylomes, 31,975 tracks in all). Testis and other
  germline samples were left out; `--label` selects another label.
- **One request per methylome,** 5 seconds apart, no answer cut short by UCSC. `maxItemsOutput=-1`
  asks for UCSC's maximum number of items; the largest track has 101,859.
- **Code.** `scripts/methylation/methbase2_hmr.py` (`list`, `fetch`, `check-chrom`, `summarize`;
  standard library only; its docstring has the rules it keeps: nothing overwritten or deleted, a
  file written whole or not at all, a run that stopped can be started again),
  `scripts/slurm/methbase2_hmr.sh` and `tests/test_methbase2_hmr.py` (no network). The union is
  the `union` step of the wrapper alone: the script has no part in it.

```
STEP=trial  scripts/submit.sh scripts/slurm/methbase2_hmr.sh --time=0:30:00
STEP=full   scripts/submit.sh scripts/slurm/methbase2_hmr.sh
STEP=verify scripts/submit.sh scripts/slurm/methbase2_hmr.sh --time=0:30:00
STEP=union  scripts/submit.sh scripts/slurm/methbase2_hmr.sh --time=0:30:00    no network; refuses to replace the table
```

| Job, 2026-12-17 | What | Result |
| --- | --- | --- |
| 25076765 | trial | stopped at the first three-column track, which the script then refused; 12 s |
| 25076884 | trial, after the script took both kinds | two methylomes saved; chr22 of `ERP110208_ERX2735840_HMR` asked again on its own: the same 1,099 regions as in the file; 9 s |
| 25076904 | full | 161 fetched, none failed, 161 requests; 15 min 20 s, 230 MB |
| 25077124 | verify | nine checks passed, no methylome flagged; 35 s |
| 25077528 | union | `allsamples_union.hmr.bed`: 120,984 regions, 438,483,930 bases; 34 s, 1.1 GB |

The nine checks: every selected track has a file and a checksum; the file is the one its checksum
names; it has its row in `fetched.tsv`; every line has the same three or six fields with whole
numbers; chromosome names start with `chr`; `0 <= start < end`; sorted; no region twice; no two
regions overlap.

## The download rule

`CLAUDE.md` forbids downloading from Ensembl or any other data repository. The user authorised an
exception for this task only (2026-12-17): the hg38 track list of the MethBase2 hub and the HMR
records of the selected sperm methylomes, from `api.genome.ucsc.edu`. No other track (methylation
levels, coverage, PMD, AMR), no other genome and no request to `smithlab.usc.edu` was part of it.
The rule stands for everything else, a later run of this script included.

## Not done

- Choosing methylomes, by coverage or otherwise. All 161 are kept; the methylation levels and
  coverage tracks that would say how deep each is were not downloaded.
- Any combination of the methylomes other than the union: the regions that most or all of them
  share, or the number of methylomes at each base.
- Chromosome names of the pipeline, and placing the regions on the pipeline's regions.
- What the seven studies are (donors, conditions): only their accessions and track labels are here.
