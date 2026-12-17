# Filtering

These instructions assume `docs/pipeline_downloaddata.md` is finished: `Udenv` is
installed with the package (`pip install -e .`), `DATA_HUMCHIMPORANGOR114` points at the
alignment root, and the raw `eti` output sits under `<region>/alldata_chrm<chr>/`.

```
micromamba activate Udenv
export DATA_HUMCHIMPORANGOR114=/path/to/HumChimpOranGor_10_114
```

Every command takes `--chrm` (one of `1`-`22`, `X`, `Y`) and `--submodel`
(`singlent` or `trinuc`). The submodel only changes the motif length passed to
`omit_degenerates` (1 or 3) and the output filename: `singlent_filtered.fa` or
`trinucleotide_filtered.fa`, each with a `_alnstat.txt` holding the alignment length.
Outputs land in `<region>/chrm<chr>/` next to the region's raw data store. The files of the
non-cds regions carry one more label, that of the gap flank (stage 3 below).

## Stage 1: cds

`eti homologs` produces unaligned collections of orthologous cds. Stage 1 renames the
species, trims stop codons, codon-aligns with the guide tree
`(Human:0.06,Chimpanzee:0.06,Orangutan:0.14)`, drops degenerate columns (masked `?`,
gaps, non-nucleotide symbols) and concatenates the genes of a chromosome:

```
ud align-cds --chrm $chr --submodel singlent
ud align-cds --chrm $chr --submodel trinuc
```

For the trinucleotide models, every trinucleotide with a degenerate position is removed
rather than every column.

## Stage 2 (removed)

There is no stage 2 any more. It used to cut the intron alignments at the first and last masked
position into introns5UTR, introns3UTR and introns_nonUTR. utr5, utr3 and introns are now located
by coordinates and extracted separately (`docs/pipeline_downloaddata.md`), so they go through
stage 3 like every other non-cds region.

## Stage 3: the non-cds regions

intergenicAR, intronsAR, distalIG, proximal5IG, proximal3IG, utr5, utr3 and introns arrive
aligned. They are renamed and filtered:

```
ud filter-noncds --chrm $chr --submodel singlent [--gap-flank 6]
ud filter-noncds --chrm $chr --submodel trinuc   [--gap-flank 6]
```

Since 2026-12-15 the filter does not keep the columns next to a gap, where the alignment is least
reliable. Every raw fragment is one block of alignment and goes through
`estimating_ud.flank_filter.filter_block`:

1. **Slices.** A gap is a column with `-` in one, two or all three species. Many of them are gaps
   in all three: the fragments are cut out of the alignment of ten species, and a column is a gap
   in the three wherever another species has an insertion. Every run of gap columns is widened by
   the flank, 6 alignment columns on each side (`--gap-flank`, default `regions.GAP_FLANK`). A `?`
   column inside those 6 counts as one of them. What is left between the widened runs are the
   slices. A masked base (`?`) is not a gap, and the two ends of a fragment are left alone.
2. **`omit_degenerates` on each slice.** It drops every column that holds a `?` or any other symbol
   than A, C, G, T. With `--submodel trinuc` it drops whole trinucleotides, read from the first
   column of the slice, and the one or two columns left over at its end.
3. **Join.** What survives of the slices is joined into the filtered block, and the blocks of a
   chromosome are concatenated in the order of the data store.

With a gap in the orangutan at columns 11 and 12 and a flank of 6:

```
column      1234567890123456789012
Human       ACGTACGTACGTACGTACGTAC
Chimpanzee  ACGTACGTACGTACGTACGTAC
Orangutan   ACGTACGTAC--GTACGTACGT
kept        ====xxxxxx--xxxxxx====
```

Three files are written per region, with the flank in their names (`_gapflank_<x>bpomitted`
before the extension):

| File | Content |
| --- | --- |
| `<label>_gapflank_6bpomitted.fa` | the filtered alignment (`<label>` is `singlent_filtered` or `trinucleotide_filtered`) |
| `<label>_alnstat_gapflank_6bpomitted.txt` | its length |
| `<label>_stretches_gapflank_6bpomitted.csv` | where its columns lie on the genome |

The stretches table has one row per run of consecutive kept columns of a fragment: `fragment`,
`strand`, `genome_start`, `genome_stop`, `aln_start`, `aln_stop`. `aln_start` and `aln_stop` are the
columns in the filtered file (0-based, stop not included); `genome_start` and `genome_stop` the
Human bases on the plus strand, numbered as in the name of the Human record; `strand` the strand
that record is written on (-1: the stretch is the reverse complement of the genome). A stretch
holds no gap, so its Human bases are consecutive. The three genome columns are empty for a fragment
whose Human record cannot be placed (the command prints how many there are).
`ud triplets-sitesin-trinucmodel` reads the table of the trinucleotide alignment, since 2026-12-17:
it counts the Human trinucleotides of the stretches (U_T on the sites in the trinucleotide model,
`docs/pipeline_constraint_estimates.md`) and stops on a stretch without coordinates. There is none
in the trinucleotide tables of chromosomes 1-22.

`omit_degenerates` does not report the columns it kept, so `filter_block` works them out a second
time and stops with an error unless they are the filtered block, letter by letter.

On chromosome 22, with the raw folders of 2026-12-15: utr5 keeps 36,348 columns (trinuc), utr3
331,110 and intergenicAR 3,875,541, in 3 s, 4 s and 20 s; every stretch was placed and its Human
bases were the reference genome at its coordinates. Measured on 2026-12-14 on up to 400 fragments
of each region of chromosome 22, the filter keeps 82% to 88% of the columns `omit_degenerates`
alone kept of the same fragments.

The filter used before (`omit_degenerates` on the whole fragment, no flank) cannot be run any more.
Its files, `<label>.fa` and `<label>_alnstat.txt` without the gap-flank label, stay in the data
store; nothing reads them since 2026-12-17, when `ud triplets-sitesin-trinucmodel` went over to
the gap-flank files. cds is not filtered this way: stage 1 keeps its filter and its file names.

## Human sequence per region

The earlier mutability calculation read the unaligned Human sequence of every region,
concatenated per chromosome at full length (no truncation to whole trinucleotides; it counted
overlapping triplets). The current one, `ud mutability`, reads the trinucleotide counts of
`ud human-triplets` instead (`docs/pipeline_constraint_estimates.md`), so `human_seq.fa` no
longer feeds the mutation rates.

```
ud human-seq --chrm $chr
```

This writes `<region>/chrm<chr>/human_seq.fa` for every region of `regions.REGIONS` (ten since 2026-12-16, with `intergenic_RNA`; nothing reads its file, so give `--region` to leave it out).

## SLURM

`scripts/slurm/` holds one `--array=1-24` wrapper per stage (task ID to chromosome),
running the singlent then the trinuc invocation. Submit from the repo root so that
`SLURM_SUBMIT_DIR` is the repo and `logs/` is created:

```
scripts/submit.sh scripts/slurm/01_align_cds.sh
scripts/submit.sh scripts/slurm/03_filter_noncds.sh
scripts/submit.sh scripts/slurm/03b_human_seq.sh
```

Wrapper 03 filters with the default flank; `GAP_FLANK=<columns>` in front of `scripts/submit.sh`
gives another (the same value is then needed for wrappers 04 and 05).

`ud filter-noncds`, `ud human-seq` and `ud fit` process every region of their stage unless
`--region` is given (repeatable). The wrappers 03, 03b and 04 take the same selection from the
`REGIONS` variable, for example after re-extracting only some regions:

```
REGIONS="utr5 utr3 introns" scripts/submit.sh scripts/slurm/03_filter_noncds.sh
```

Logs are `logs/<job name>_<array job>_<task>.out|err`. When a task fails, read the `.err`.
`AttributeError: 'NotCompleted' object has no attribute 'write'` means every fragment of a
region was rejected (alignment of length 0) and can usually be ignored. List the other
failures with

```
find logs -maxdepth 1 -type f -name "*.err" -size +0c -exec grep -FL "AttributeError: 'NotCompleted' object has no attribute 'write'" {} \; > runs_with_errors.txt
```

A `FileNotFoundError` for `cds/chrmY` is expected: there is no cds alignment for Y.

## Dealing with storage limitations

Once stages 1 to 3 and `ud human-seq` have run for a region, its raw
`alldata_chrm<chr>` folders can be archived and deleted:

```
tar -cf - "$region" | pigz -p <processors> > "$region.tar.gz"
```
