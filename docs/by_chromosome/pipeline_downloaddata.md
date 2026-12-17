# Installation and download

## The environment

Everything, downloads included, runs in one micromamba environment named `Udenv`
(Python 3.14, cogent3 2026.12.11, ensembl_tui 0.7.10). From the repo root:

```
micromamba create -f environment.yml
micromamba activate Udenv
pip install --no-deps -r requirements-udenv.txt
pip install --no-deps -e .
python -m ipykernel install --user --name Udenv
```

`requirements-udenv.txt` is the exact `pip freeze` of the working environment. It is
installed with `--no-deps` because one of its pins is one pip's resolver would refuse:

- `cogent3-h5seqs==0.9.1` although ensembl_tui 0.7.10 pins 0.7.3. Reading the existing
  `install/` (built with 0.7.3) works with 0.9.1. Writing a fresh install with 0.9.1 has
  not been verified. If `eti install` fails, the version ensembl_tui declares is
  `cogent3-h5seqs==0.7.3`; that has not been tried with cogent3 2026.12.11 either.

`pip check` reports that conflict. That is expected.

`ensembl_tui`, `cogent3`, `scinexus` and `duckdb` move together. ensembl_tui 0.7.10 (installed
2026-12-14) declares `cogent3>=2026.12.11`, `scinexus>=2026.10.26` and `duckdb>=2.0`; the
environment has cogent3 2026.12.11, scinexus 2026.10.26 and duckdb 2.0.1. The pins
`scinexus==2026.9.12` and `duckdb<2` that ensembl_tui 0.7.9 needed are no longer used. 0.7.10
adds `eti alignments --strict_masking`: with `--mask_shadow`, a sequence that has none of the
listed biotypes is masked entirely. The download wrappers do not pass it.

Tell the pipeline where the alignments are, once. Copy `.env.example` to `.env` in the repo
root and set the path there:

```
DATA_HUMCHIMPORANGOR114=/xdisk/masel/uliseshmc/EstimatingUd/HumChimpOranGor_10_114
```

`.env` is gitignored. Every `ud` command, notebook, `scripts/submit.sh` and SLURM wrapper reads
it when the `DATA_HUMCHIMPORANGOR114` variable is not already exported; exporting it in
`~/.bashrc` works too and takes precedence.

## Downloading and installing the alignments

```
micromamba activate Udenv
eti download -c HumChimpOran_10_114.cfg
cd HumChimpOran_10_114
eti install -d download -np <number of processors>
```

If a previous installation fails you can use `-f` to force the installation. `eti installed
-i install` shows the package versions an install was built with.

# Sampling the genomic regions

Each region below has a SLURM array wrapper in `scripts/download/by_chromosome/` (one task per
chromosome, 1-22, X, Y). Submit them from the repo root:

```
scripts/submit.sh scripts/download/by_chromosome/cds.sh
```

The wrappers activate `Udenv`, read `$DATA_HUMCHIMPORANGOR114`, and after each
`eti alignments` run print a mask report: how many fragments contain no `?`, a percentage of
masked human bases over the first 200 fragments, and the number of `not_completed` records. A
download whose masking failed shows close to 100% of fragments without `?` and close to 0% masked
bases (this happened once for five regions; see `docs/todo.md`). The percentage divides the masked
bases by the other characters of the Human rows, gaps included, so it is not the masked share and
can pass 100% (102.3% for distalIG on chromosome 15 in the extraction of 2026-12-14; "Intergenic
RNA" below has a worked case). Check the `.out` logs before filtering.

## CDS

`eti homologs` exports one-to-one orthologous cds collections (unaligned; the pipeline
codon-aligns them in stage 1):

```
eti homologs -i install/ --outdir cds/alldata_chrm$chr --ref human --coord_names $chr
```

## UTRs and introns (located by coordinates)

The 5' UTR, the 3' UTR and the introns are defined by where the installed annotation puts them, not
by where masked positions fall in an alignment. Write the location tables once:

```
ud genic-coords
```

This reads each protein-coding gene's canonical transcript from `install/` and writes, per
chromosome, into `$DATA_HUMCHIMPORANGOR114/genic_coordinates/`:

- `chrom<chr>_utr5.tsv`, `chrom<chr>_utr3.tsv`: exon sequence outside the coding sequence, 5' or 3'
  by the gene's strand
- `chrom<chr>_genes_merged.tsv`: the protein-coding gene spans, overlapping genes merged

Where genes overlap, a position is coding first, then UTR, then intron, so no position is counted
twice. Positions that are 5' UTR of one gene and 3' UTR of another are in neither UTR table.

The UTRs are extracted with all repeats masked. `allAR_1column.txt` lists the twelve repeat types of
the install: Type I Transposons/LINE, Type I Transposons/SINE, Type II Transposons, LTRs, Centromere,
Dust, Low complexity regions, RNA repeats, Satellite repeats, Simple repeats, Tandem repeats and
Unknown.

`Dust` is in every list used with `--mask` (`allAR_1column.txt`, `cds_allAR_1column.txt`,
`exons_allAR_1column.txt` and `RNA_allAR_1column.txt`), so it is masked in utr5, utr3, introns and
the proximal 5', proximal 3' and distal intergenic regions. It is not in `focalAR_1column.txt`, so it is not one of the repeats
that intronsAR and intergenicAR keep; a `Dust` stretch inside a focal repeat stays there as part of
that repeat. The coding sequences are extracted without any repeat list.


```
eti alignments -i install -od utr5/alldata_chrm$chr --align_name "10_primates.epo" --ref human --mask allAR_1column.txt --ref_coords genic_coordinates/chrom${chr}_utr5.tsv
eti alignments -i install -od utr3/alldata_chrm$chr --align_name "10_primates.epo" --ref human --mask allAR_1column.txt --ref_coords genic_coordinates/chrom${chr}_utr3.tsv
```

The introns are the merged gene spans with every exon of the canonical transcripts and all repeats
masked. The mask list `exons_allAR_1column.txt` is `mrna` followed by `cds_allAR_1column.txt`
(`cds` plus every unique entry of the first column of the repeats table; list the biotypes with
`eti species-summary -i install/ --species human`):

```
{ echo mrna; cat cds_allAR_1column.txt; } > exons_allAR_1column.txt
eti alignments -i install -od introns/alldata_chrm$chr --align_name "10_primates.epo" --ref human --mask exons_allAR_1column.txt --ref_coords genic_coordinates/chrom${chr}_genes_merged.tsv
```

The wrappers are `scripts/download/by_chromosome/utr5.sh`, `utr3.sh` and `introns.sh`. They refuse to write into
a folder that already holds fragments; `REPLACE_EXISTING=1 scripts/submit.sh scripts/download/by_chromosome/introns.sh`
deletes the folder first. Until 2026-11 `introns/alldata_chrm<chr>` held one fragment per gene with
only coding sequence and repeats masked; those folders must be replaced before filtering.

<!-- Bug caution
eti species-summary outputs two columns for the repeats biotypes. We use all the unique entries in the first column.
-->

## Intronic ancestral repeats

Mask everything except ancestral repeats. We focus on LTRs, Type I Transposons/LINE,
Type I Transposons/SINE and Type II Transposons, listed in `focalAR_1column.txt`. The sequence is
taken from the merged protein-coding gene spans, the table the introns are extracted from
(`ud genic-coords`), so a position that lies in two overlapping genes is extracted once:

```
eti alignments -i install -od intronsAR/alldata_chrm$chr --align_name "10_primates.epo" --ref human --mask_shadow focalAR_1column.txt --strict_masking --ref_coords genic_coordinates/chrom${chr}_genes_merged.tsv
```

`--mask_shadow` masks everything outside the listed repeats, in every species from its own
annotation. With `--strict_masking` (ensembl_tui 0.7.10) a record that holds none of them is masked
entirely; `--mask_shadow` alone returned such a record entirely unmasked. `--strict_masking` is a
flag, takes no file, needs `--mask_shadow` and is refused together with `--mask_ref`. intronsAR and
intergenicAR are extracted with it since 2026-12-14 ("The extraction of 2026-12-14" below).

Until 2026-12-09 this was `--coord_names $chr`, one fragment per gene (`ENSG....fa`), which held
the positions of overlapping genes more than once (5.4% of the filtered trinucleotide alignment
over chromosomes 1-22). All 24 chromosomes were extracted again on 2026-12-09 (jobs 25015960 and
25020255, with ensembl_tui 0.7.9); stage 3 refuses a folder that still holds per-gene files. Focal repeats that lie inside exons are kept on
purpose (1.1% of the focal repeat bases of the spans; user's decision, 2026-12-09). The records
that hold no focal repeat, which that extraction left entirely unmasked and the user had decided to
keep on 2026-12-09, are masked entirely since the extraction of 2026-12-14. RNA genes are not
masked in intronsAR or intergenicAR: RNA sequence inside a focal repeat stays (user's decision,
2026-12-14).

## Intergenic regions

Intergenic sampling needs explicit coordinates (`--ref_coords`). Write them once:

```
ud intergenic-coords
```

This reads the protein-coding genes from `install/` (the same gene set as `ud genic-coords`) and
writes, per chromosome, into `$DATA_HUMCHIMPORANGOR114/intergenic_coordinates/`, replacing the tables
already there:

- `chrom<chr>_intergenic.tsv`: all intergenic sequence, for intergenicAR. Intergenic is the whole
  chromosome minus the merged protein-coding gene spans, so it is the exact complement of
  `genic_coordinates/chrom<chr>_genes_merged.tsv`. Non-coding genes (lncRNA, pseudogenes, small RNAs)
  count as intergenic unless they lie inside a protein-coding span. The tables keep them; the RNA
  genes are masked when the proximal and distal classes are extracted (below).
- `chrom<chr>_proximal5_IG_coordinates.tsv`, `chrom<chr>_proximal3_IG_coordinates.tsv`,
  `chrom<chr>_distal_IG_coordinates.tsv`: the intergenic table split into three classes.
- `chrom<chr>-intragenic.tsv`: one row per protein-coding gene with its strand, for reference.

The split follows the gene strand: the 3 kb upstream of a protein-coding gene are proximal 5', the
3 kb downstream are proximal 3', and the rest of a gap is distal (`--proximal-distance` changes the
3 kb). A gap shorter than twice that distance has no distal part: between divergent genes it is all
proximal 5', between convergent genes all proximal 3', and between tandem genes the upstream window
takes up to 3 kb and proximal 3' gets the remainder. A gap at a chromosome end has one window, on the
gene side. Every intergenic position is in exactly one of the three classes; the command refuses to
write a table otherwise. Intervals are 0-based and half-open, the convention of `--ref_coords`.
Repeats are not removed here; they are masked at extraction (below). `--chrm` and `--outdir` restrict
and redirect the output. The rules and the decisions behind them are in the docstring of
`src/estimating_ud/intergenic_coords.py`.

Intergenic ancestral repeats (the neutral reference):

```
eti alignments -i install -od intergenicAR/alldata_chrm${chr} --align_name "10_primates.epo" --ref human --mask_shadow focalAR_1column.txt --strict_masking --ref_coords intergenic_coordinates/chrom${chr}_intergenic.tsv
```

Proximal 5', proximal 3' and distal intergenic regions mask the RNA genes and all repeats with
`RNA_allAR_1column.txt` (since 2026-12-14; before, `allAR_1column.txt`, the repeats only):

```
eti alignments -i install -od proximal5IG/alldata_chrm${chr} --align_name "10_primates.epo" --ref human --mask RNA_allAR_1column.txt --ref_coords intergenic_coordinates/chrom${chr}_proximal5_IG_coordinates.tsv
eti alignments -i install -od proximal3IG/alldata_chrm${chr} --align_name "10_primates.epo" --ref human --mask RNA_allAR_1column.txt --ref_coords intergenic_coordinates/chrom${chr}_proximal3_IG_coordinates.tsv
eti alignments -i install -od distalIG/alldata_chrm${chr}    --align_name "10_primates.epo" --ref human --mask RNA_allAR_1column.txt --ref_coords intergenic_coordinates/chrom${chr}_distal_IG_coordinates.tsv
```

`RNA_allAR_1column.txt` is twelve gene biotype names followed by the twelve lines of
`allAR_1column.txt` (user's decisions, 2026-12-14):

```
rRNA
snRNA
scaRNA
snoRNA
ribozyme
miRNA
vault_RNA
misc_RNA
lncRNA
sRNA
lincRNA
Y_RNA
```

- `eti` masks a gene biotype name as the whole gene, from its start to its stop, introns included.
  The masked RNA sequence is therefore mostly lncRNA gene span, not RNA exon: on chromosomes 1-22
  the lncRNA gene spans cover 305.1 Mb of the 698.4 Mb of distalIG, the RNA exons 26.4 Mb
  (`docs/todo.md` has the table for every region).
- There is no `--mask_ref`, so every species is masked from its own annotation, RNA genes and
  repeats alike, as in every other extraction. Stage 3 drops a column when any of Human, Chimpanzee
  and Orangutan is masked there. The annotations are uneven: Human (GENCODE 48) has 34,882 `lncRNA`
  genes, the chimpanzee 1,778 `lincRNA` genes and no `lncRNA`, the orangutan 612 `lncRNA` and 718
  `Y_RNA` genes. `lincRNA` and `Y_RNA` are in the list for those two species. The names are matched
  exactly; a name that is not a gene biotype of a species is looked up among its repeat types and
  matches nothing.
- Not in the list, so not masked: pseudogenes (transcribed ones and `rRNA_pseudogene` included),
  `TEC` and the IG/TR segments.
- The other regions do not mask RNA genes: introns keep `exons_allAR_1column.txt` (user's decision,
  2026-12-14), so an RNA gene inside a protein-coding gene remains intron sequence, and the two
  ancestral-repeat regions keep the RNA sequence that lies in a focal repeat.

The four wrappers are `scripts/download/by_chromosome/intergenicAR.sh`, `proximal5IG.sh`, `proximal3IG.sh` and
`distalIG.sh`. Like the UTR and intron wrappers, they refuse to write into a folder that already holds
fragments; submitting with `REPLACE_EXISTING=1` makes `eti` delete the folder first. After new
coordinate tables are written, all four classes have to be extracted again for the alignments to
match them.

### The extraction of 2026-12-14

distalIG, proximal5IG, proximal3IG, intergenicAR and intronsAR were extracted again on all 24
chromosomes with the calls above (ensembl_tui 0.7.10, `REPLACE_EXISTING=1`; jobs 25047864,
25047867, 25047869, 25047865 and 25047866, finished 2026-12-15). All 120 tasks completed with no
`not_completed` record, and every raw folder holds as many fragments as before. The longest task
took 5.7 h (distalIG) and the peak memory was 10.8 GB. cds, utr5, utr3 and introns were not
extracted again.

Checked on chromosome 22: no position inside a gene of the twelve biotypes is left unmasked in the
species that annotates it (distalIG, proximal5IG, proximal3IG), and no record of intergenicAR or
intronsAR without a focal repeat is left unmasked. The cost, in columns where Human, Chimpanzee and
Orangutan all hold a base (the stage 3 rule; "before" is the length of `singlent_filtered.fa` of
the earlier extraction):

| Region, chromosome 22 | Before | Now | Change |
| --- | --- | --- | --- |
| distalIG | 3,347,880 | 1,588,653 | 53% fewer |
| proximal5IG | 262,025 | 166,935 | 36% fewer |
| proximal3IG | 227,639 | 173,222 | 24% fewer |
| intergenicAR | 4,562,930 | 4,545,543 | 0.4% fewer |
| intronsAR | not counted | 5,888,129 | |

The other chromosomes were not counted. Only the raw folders are of these calls. On 2026-12-15
stage 3, `human-seq`, stage 4, stage 5 and the quality branch had not been run on them, so the
filtered alignments, `human_seq.fa`, the fits, `nonmasked_alldata_chrm<chr>/`,
`quality_aligned_chrm<chr>/` and every table were still of the earlier extractions, and
`ud triplets-sitesin-trinucmodel` writes no table for these regions until stage 3 has been run
again. Compare the date of `<region>/chrm<chr>/*_filtered.fa` with that of the raw folder before
using a result.

`eti` writes the records of a fragment in no fixed order: two extractions with the same call hold
the same records but are not the same files byte for byte.

With `mrna` or `cds` in the list and no `--mask_ref`, a record can fail with `locations must be
ordered smallest-> largest`: on chromosome 22 the row 20982268-20999032 of `genes_merged` does, on
a chimpanzee scaffold record (KV421362.1), and `introns/alldata_chrm22` holds no fragment of that
row although its `not_completed` folder is empty. No RNA or repeat name raises it. The row is
16,764 bp, exactly the positions found missing from the introns of chromosome 22 on 2026-11-25;
2.2 Mb are missing over 14 chromosomes, and whether those are rows lost the same way was not
checked (`docs/todo.md`, "Closed on 2026-12-15").

`--align_name` is matched as a glob against the installed alignment names; quote it or use
the exact name as above.

## Intergenic RNA

Added 2026-12-14. The class is the RNA genes that proximal5IG, proximal3IG and distalIG mask since
the same day, extracted on their own. The 24 tables were written on 2026-12-14 and all 24
chromosomes were extracted on 2026-12-14 and 15. Since 2026-12-16 the class is one of the
pipeline's regions (`regions.REGIONS`) for its constraint: stages 3, 4 and 5 treat it like every
non-cds region. No U_T command counts it (`docs/todo.md`).

Write the coordinates once, after `ud intergenic-coords`:

```
ud rna-coords
```

This reads every gene of the Human annotation from `install/` and writes
`$DATA_HUMCHIMPORANGOR114/rna_coordinates/chrom<chr>_intergenic_RNA.tsv`. The rules (user's
decisions, 2026-12-14; docstring of `src/estimating_ud/rna_coords.py`):

- RNA sequence is every transcript, from its start to its stop, introns and exons, of the genes of
  ten gene biotypes: `rRNA`, `snRNA`, `scaRNA`, `snoRNA`, `ribozyme`, `miRNA`, `vault_RNA`,
  `misc_RNA`, `lncRNA` and `sRNA` (the names at the top of `RNA_allAR_1column.txt`). The gene
  biotype decides, not the transcript biotype. In Ensembl 114 the transcripts of an RNA gene cover
  its whole span, so this is also the RNA gene spans, what `eti` masks for a gene biotype name. (The
  first version, of the same day, took the exons only.)
- Only the part outside the merged protein-coding gene spans is kept. RNA transcript inside a
  protein-coding gene is left out: there is no intronic RNA class.
- The exons of the genes of every other biotype are removed, wherever they lie, also inside the
  intron of an RNA gene: pseudogenes, TEC and the IG/TR segments. RNA sequence inside the intron of
  a pseudogene stays.
- The strand column is the strand of the RNA genes a row comes from, 0 where genes of both strands
  contribute. `eti` reads only species, chromosome, start and stop.

The command writes nothing for a chromosome when an RNA or protein-coding gene has an exon outside
its span, the span of an RNA gene and its transcripts differ outside the protein-coding genes (a
gene with no transcript is such a case), one of the ten names selects no gene, the table would be
empty, or the table is not inside `intergenic_coordinates/chrom<chr>_intergenic.tsv`. It prints the
sizes per chromosome and the bases removed per biotype. Counted on 2026-12-14 from the annotation,
before any table was written:

| | Table (bp) | Rows | Of which RNA exon (bp) | Removed on other exons (bp) | Outside the Human repeats (bp) |
| --- | --- | --- | --- | --- | --- |
| Chromosomes 1-22 | 700,716,445 | 32,061 | 47,832,685 | 4,437,990 | 314,617,780 |
| X | 29,336,993 | 1,111 | 1,697,653 | 194,976 | 10,359,677 |
| Y | 5,593,946 | 638 | 382,889 | 98,151 | 2,367,854 |

A run over chromosomes 1-22 must print 700,716,445 bp in 32,061 rows. Of the 314.6 Mb outside the
Human repeats, 28,632,561 bp are RNA exon and the other 91% intron, almost all of it lncRNA intron,
so a constraint of this class is mostly that of lncRNA introns. The largest table is chromosome 2,
69,834,802 bp in 3,049 rows; the longest row is 1.35 Mb.

The extraction masks all repeats with `allAR_1column.txt` and has no `--mask_ref`, so each species
is masked from its own repeat annotation, as for utr5 and utr3:

```
eti alignments -i install -od intergenic_RNA/alldata_chrm${chr} --align_name "10_primates.epo" --ref human --mask allAR_1column.txt --ref_coords rna_coordinates/chrom${chr}_intergenic_RNA.tsv
```

The wrapper is `scripts/download/by_chromosome/intergenic_RNA.sh` (`--mem=16gb`, 12 h; with that memory Puma
allocates 4 CPUs and 20 GB to a task). Chromosome 22 was extracted on 2026-12-14 (job 25047873):
8,038,304 bp of table in 869 rows took 32 min 25 s with 6.9 GB at the peak, about 15 Mb of table
per hour, which gives about 4.7 h for the largest table (the distalIG tasks: about 14 Mb per hour,
8.5 GB at the peak). It wrote 748 fragments, 113 of them without `?`, and no `not_completed`
record. The other 23 chromosomes followed (job 25049221, `--array=1-21,23-24%5`, from 15:37 on
2026-12-14 to 01:49 on 2026-12-15): 23 of 23 tasks completed, no `not_completed` record, the
longest 4 h 42 min (chromosome 2), 9.6 GB at the peak (chromosome 1), about 179 CPU-hours.
`intergenic_RNA/` holds 34,117 fragments in 5.1 GB.

The masked share of the Human bases, counted on 2026-12-15 over every fragment without the gaps,
is what the annotation predicts (55.1% on chromosomes 1-22):

| | Table rows | Fragments | Human records | Masked (bp) | Not masked (bp) | Masked share | Human bases / table bp |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Chromosomes 1-22 | 32,061 | 32,673 | 39,031 | 394,446,085 | 323,157,550 | 55.0% | 1.02 |
| X | 1,111 | 1,248 | 1,323 | 18,521,865 | 10,330,754 | 64.2% | 0.98 |
| Y | 638 | 196 | 394 | 1,595,072 | 1,210,697 | 56.8% | 0.50 |

Per autosome the share lies between 52.1% (chromosome 13) and 56.8% (chromosome 11), except
chromosome 19 with 63.0%. On chromosome 22 it is 4,686,754 of 8,596,074 (54.5%). The wrapper's
mask report prints 44.9% for chromosome 22 and 35% to 50% for the other autosomes, because it
divides the masked bases by the other characters of the Human rows, gaps included (43% of those
rows are gaps), over the first 200 fragments. Read its figure as "well above 0", not as the masked
share.

The last column compares the Human sequence in the fragments with the table. It is above 1 where
fragments carry more than one Human record (on chromosome 22, 148 of the 748 do, up to nine;
distalIG and intronsAR on chromosome 22 have such fragments too), and below 1 where part of the
table has no alignment block:

- Chromosome 9 holds 30% more Human sequence than its table: 3,074 Human records in 1,688
  fragments. Chromosome 16 has 2,515 records in 1,497 fragments.
- Chromosome Y holds half of its table: 196 fragments from 638 rows.
- Chromosomes 19 and 20 hold 89% and 94% of theirs.

Not measured: how much of the class passes the stage 3 filter, and how much the chimpanzee and
orangutan repeats mask beyond the Human ones.

The class is to become a region of the pipeline (user's decisions, 2026-12-15: it gets a
constraint, enters U_obs as a ninth region, and is fitted with both models). On that day it was not
in `regions.REGIONS` and no stage read these fragments; the plan and what has to be in place first
are in `docs/todo.md` ("Plan to make `intergenic_RNA` a region").

How the class sits beside the others:

- The raw folders of proximal5IG, proximal3IG and distalIG are extracted with
  `RNA_allAR_1column.txt` since 2026-12-14, which masks each RNA gene from its start to its stop:
  they share no Human position with this class, which is what was masked out of them, less the
  removed exons. Their filtered alignments and fits were still of the extraction with
  `allAR_1column.txt` on 2026-12-15, and those hold every intergenic RNA position too (314.6 Mb
  outside the Human repeats on chromosomes 1-22), until stages 3 and 4 are run again.
- intergenicAR keeps its RNA sequence. Intergenic RNA has the focal repeats masked, so the focal
  repeats of intergenicAR are not in it. Since the extraction with `--strict_masking` the
  intergenicAR records with no focal repeat are masked entirely and no longer overlap it.
- The 4.4 Mb removed here because it is pseudogene, TEC or IG/TR exon inside an RNA gene is in no
  class, apart from its focal repeats, which stay in intergenicAR.

## Notes kept from earlier testing

### mafft alignments

To test alignment quality I used mafft to align the sequences. I started by removing gaps
and outputting the sequence collections to introns/mafft_aligned/unaligned_seqs, then

```
mafft --auto --treein tree.mafft sequence/.fa > ../sequence.fa
```

where the guide tree.mafft tree I used is

    1     2    0.06000    0.06000
    1     3    0.04000    0.10000

or in Newick format (3_Gorilla:0.1,(2_Chimpanzee:0.06,1_Human:0.06):0.04);

<!-- Bug caution

The eti alignments command was at one point unstable: it sometimes gave many warnings about
negative indexes, and in those cases the resulting files had no masked positions (no
question marks). The mask report printed by the download wrappers is there to catch this.

Code to debug this includes only focusing in one genomic region instead of multiples.
For this create a file "chrom22-selected.tsv" and manually indicate the coordinates needed.
My testing coordinates are 22:15915800-16141765. Then run

eti alignments -i install -od selected-subset21 --ref human --ref_coords chrom22-selected.tsv --mask_shadow focalAR_1column.txt --align_name "10_primates.epo"

-->

<!-- To check later

#Creates intragenic alignments for chromosome 22
eti alignments -i install -od test_intragenic --align_name "*primates*" --ref human --mask_shadow ancestralrepeats_list.txt --coord_names 22 --mask_ref --limit 10

#testing using the names of the alignment types instead of a file
eti alignments -i install --outdir test_intragenic --align_name "*primates*" --ref human --mask_shadow "SINE?/tRNA,SINE?,SINE/tRNA-Deu,SINE/tRNA,SINE/5S-Deu-L2,SINE/tRNA-RTE,SINE/MIR,SINE/Alu" --coord_names 22 --mask_ref --limit 2

#testing using the names of the alignment types instead of a file
eti alignments -i install --outdir test_intragenic --align_name "*primates*" --ref human --mask "cds" --coord_names 22 --mask_ref --limit 2

#Creates a sample of alignments of 20 genes from chromosome 1
eti alignments -i install/ --outdir aligns_demo/ --align_name '*primate*' --ref=human --limit=20 --coord_names=1

#Creates a sample of LINE alignments
eti alignments -i install --outdir aligns_line/chromosome1 --align_name '*primate*' --coord_names 1 --ref human --limit 10 --mask_shadow LINE --mask_ref

#Creates a sample of intron alignments
eti alignments -i install --outdir aligns_line/introns --align_name '*primate*' --coord_names 1 --ref human --limit 10 --mask cds --mask_ref

#Get gff3 annotations for humans
cd pathtodownloadannotations/
rsync -av rsync://ftp.ebi.ac.uk/ensemblorg/pub/release-112/gff3/homo_sapiens ./

-->
