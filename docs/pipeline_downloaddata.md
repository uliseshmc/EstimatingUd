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

Each region below has a SLURM array wrapper in `scripts/download/` (one task per
chromosome, 1-22, X, Y). Submit them from the repo root:

```
scripts/submit.sh scripts/download/cds.sh
```

The wrappers activate `Udenv`, read `$DATA_HUMCHIMPORANGOR114`, and after each
`eti alignments` run print a mask report: how many fragments contain no `?` and what share
of the sampled human bases is masked. A download whose masking failed shows close to 100%
of fragments without `?` and close to 0% masked bases (this happened once for five regions;
see `docs/todo.md`). Check the `.out` logs before filtering.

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

`Dust` is in every list used with `--mask` (`allAR_1column.txt`, `cds_allAR_1column.txt` and
`exons_allAR_1column.txt`), so it is masked in utr5, utr3, introns and the proximal 5', proximal 3'
and distal intergenic regions. It is not in `focalAR_1column.txt`, so it is not one of the repeats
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

The wrappers are `scripts/download/utr5.sh`, `utr3.sh` and `introns.sh`. They refuse to write into
a folder that already holds fragments; `REPLACE_EXISTING=1 scripts/submit.sh scripts/download/introns.sh`
deletes the folder first. Until 2026-11 `introns/alldata_chrm<chr>` held one fragment per gene with
only coding sequence and repeats masked; those folders must be replaced before filtering.

<!-- Bug caution
eti species-summary outputs two columns for the repeats biotypes. We use all the unique entries in the first column.
-->

## Intronic ancestral repeats

Mask everything except ancestral repeats. We focus on LTRs, Type I Transposons/LINE,
Type I Transposons/SINE and Type II Transposons, listed in `focalAR_1column.txt`:

```
eti alignments -i install -od intronsAR/alldata_chrm$chr --align_name "10_primates.epo" --ref human --mask_shadow focalAR_1column.txt --coord_names $chr
```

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
  count as intergenic unless they lie inside a protein-coding span.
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
eti alignments -i install -od intergenicAR/alldata_chrm${chr} --align_name "10_primates.epo" --ref human --mask_shadow focalAR_1column.txt --ref_coords intergenic_coordinates/chrom${chr}_intergenic.tsv
```

Proximal 5', proximal 3' and distal intergenic regions mask all repeats with
`allAR_1column.txt` (the entries of `cds_allAR_1column.txt` without `cds`; `Dust` is in both):

```
eti alignments -i install -od proximal5IG/alldata_chrm${chr} --align_name "10_primates.epo" --ref human --mask allAR_1column.txt --ref_coords intergenic_coordinates/chrom${chr}_proximal5_IG_coordinates.tsv
eti alignments -i install -od proximal3IG/alldata_chrm${chr} --align_name "10_primates.epo" --ref human --mask allAR_1column.txt --ref_coords intergenic_coordinates/chrom${chr}_proximal3_IG_coordinates.tsv
eti alignments -i install -od distalIG/alldata_chrm${chr}    --align_name "10_primates.epo" --ref human --mask allAR_1column.txt --ref_coords intergenic_coordinates/chrom${chr}_distal_IG_coordinates.tsv
```

The four wrappers are `scripts/download/intergenicAR.sh`, `proximal5IG.sh`, `proximal3IG.sh` and
`distalIG.sh`. Like the UTR and intron wrappers, they refuse to write into a folder that already holds
fragments; submitting with `REPLACE_EXISTING=1` makes `eti` delete the folder first. After new
coordinate tables are written, all four classes have to be extracted again for the alignments to
match them.

`--align_name` is matched as a glob against the installed alignment names; quote it or use
the exact name as above.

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
