# U_T across the whole genome: how the code computes it

This document began on 2026-12-07 as a plan, drafted with an AI assistant, to count Human
trinucleotides per block of each genomic region. Chunks 1 to 5 of that plan are done, and on
2026-12-08 the calculations that the notebooks held were moved into the package. The document was
rewritten on 2026-12-08, also with an AI assistant, to describe the calculation as the code does it
now. The section names "Chunk 1" to "Chunk 6" and the decision numbers are kept, because the code
and the other documents refer to them. Chunk 6 is still open.

Note of 2026-12-15: wherever this document says the constraint is the one of `ud constraint
--neutral quality`, that is the code as it is, not the method any more. The user decided on
2026-12-15 that the quality-aligned intergenicAR is no longer the neutral reference; `ud uobs` is to
read the table of `ud constraint`, and that change is not made (`docs/todo.md`, first entry of
"Analysis decisions still open"). The U_obs values quoted here are of the quality neutral.

## The calculation in one view

| What is computed | Where in the code | Command | What it writes |
| --- | --- | --- | --- |
| The blocks of each region on a chromosome (chunk 1) | `triplet_coords.py`: `chromosome_blocks`, `build_blocks` | part of `ud human-triplets` | nothing; the blocks are passed on |
| The trinucleotide table and length of each block (chunk 3) | `triplet_counts.py`: `split_at_unknown`, `count_block` | part of `ud human-triplets` | nothing |
| Counts and length per region and chromosome (chunk 4) | `triplet_counts.count_chromosome`, `by_chromosome/human_triplets.py` | `ud human-triplets --chrm <chr>` | `$DATA/human_triplets/chrm<chr>.csv` |
| Mean relative mutability per region and chromosome (chunk 5) | `by_chromosome/mutability.py`: `mutability_table`, with `oman_model.py` | `ud mutability` | `mutability_motiflength3_UTwholegenome.csv` |
| The constant that sets the 1.34e-8 average, the mutation rate and U_T (chunk 5) | `mutation.py`: `normalizer_constant`, `mutation_rates` | `ud mutability` | `UT_perregion_perchromosome_motiflength3_UTwholegenome.csv` |
| U_T, length and mean mutation rate per region (chunk 5) | `by_chromosome/mutability.py`: `ut_perregion`, `length_perregion`, `mutrate_mean_sem` | `ud mutability` | `UT_perregion_motiflength3_UTwholegenome.csv`, `length_perregion_UTwholegenome.csv`, `average_mutrates_motiflength3_mean_sem_UTwholegenome.csv` |
| The constraint U_T is multiplied by (chunk 5) | `by_chromosome/constraint.py`: `compute`, `used_constraint` | `ud constraint --neutral quality` | `trinuc_constraint_qualityneutral_window60_qualitythreshold0.5.csv` and its ENS and mean/SEM tables |
| U_obs per region and chromosome, per region, and its total (chunk 5) | `by_chromosome/uobs.py`: `per_chromosome`, `per_region`, `summary` | `ud uobs` | `Uobs_perregion_perchromosome_UTwholegenome.csv`, `Uobs_perregion_UTwholegenome.csv`, `Uobs_summary_UTwholegenome.csv` |
| The figures | notebooks 02, 04 and 05 | run the notebook | `results/figures/by_chromosome/*.png` |

All module paths are under `src/estimating_ud/`, and all tables without `$DATA` are in
`results/tables/by_chromosome/`. The notebooks read tables and draw figures; they compute no table.

Order of the commands: `ud human-triplets` for every chromosome, then `ud mutability`. Separately,
`ud quality fit-spscore` and then `ud constraint --neutral quality`. Then `ud uobs`, which reads the
tables of both.

## Why

Until 2026-12-08 U_T was computed from trinucleotide counts on `human_seq.fa`, in a notebook
(`03_estimating_mutrates.ipynb`, since removed; that code is in git history). That file is a pasted
sequence, so some of its trinucleotides do not exist in the genome:

- `ud human-seq` joined the Human sequence of every raw fragment end to end
  (`src/estimating_ud/stages/human_seq.py`, the `"".join(...)` line; removed 2026-12-17, in git
  history up to commit ad30b41).
- Inside each fragment the masked stretches (`?`) are stripped (`humanseq.seq` in `apps.py`), so the
  bases on either side of every masked stretch become neighbours. This is the main source: on
  chromosome 21, `introns` has 23,621 uninterrupted stretches in 276 fragments.
- In cds the sequence is the spliced coding sequence, so a base at an exon end has the next exon as
  its neighbour, not the intron.
- The fragments carry the Human sequence on the strand of their alignment block, so the file mixes
  both strands (about 43% of the Human records of each non-cds class on chromosome 21 are minus).

Measured on chromosome 21, 0.1% to 2.1% of the triplets span a paste point, and pasting raises the
mean mutability of the non-cds classes by 0.15% to 0.4%. Two other things also happened in that
method: fragments with two Human records were silently skipped (64 of 284 for `distalIG` on
chromosome 21), and the sites counted were only those inside an alignment block.

An earlier idea, counting on the filtered alignment blocks, was rejected on 2026-12-07 because it
discards many sites.

## The idea

1. Split the Human genome of `$DATA/install` among the genomic regions, using the same annotation the
   constraint data was extracted with. Each region becomes a list of **blocks**: a block is one
   continuous stretch of the chromosome that belongs to a single region.
2. For each block, compute two things: the table of trinucleotides found by sliding a window of
   three bases along it one base at a time, and the length of the block.
3. Add the tables of all blocks of the same region and chromosome into one table, and add their
   lengths into one length.

No sequence is ever pasted, so no artificial trinucleotide can appear. Nothing is downloaded.

**A block here is not an alignment block.** It is a piece of the Human genome sequence itself, cut out
of the whole-genome sequence at the boundaries of the annotation. The counting uses only two things:
the Human genome sequence and the annotation (genes and repeats). No alignment, no raw fragment and
no other species enters the counts. The raw alignment fragments appear in two places only: chunk 2,
which used them to check that the annotation boundaries are the right ones, and the second method of
chunk 6.

A stretch of `N` (unknown bases, mostly centromeres) ends a block and belongs to no region; otherwise
6.6 Mb of `N` on chromosome 21 alone would be counted as distal intergenic length.

## How each region is defined

The right-hand column reproduces what `eti alignments` extracted (`docs/by_chromosome/pipeline_downloaddata.md`,
`scripts/download/by_chromosome/`). In `eti`, the mask name `cds` is the canonical-transcript CDS of protein-coding
genes, `mrna` is the canonical-transcript exons of protein-coding genes, and every other name in the
list files is a `repeat_type` of the install's repeat tables. The rules are in
`triplet_coords.build_blocks`; which list file each region uses is in `triplet_coords.MASK_LIST`.

| Region | Extracted for the constraint as | Blocks on the genome |
| --- | --- | --- |
| cds | canonical CDS of one-to-one orthologs (`eti homologs`) | `cds` intervals of `genic_coords.build_partition` (decision 1) |
| utr5, utr3 | `genic_coordinates/chrom<chr>_utr5.tsv`, `_utr3.tsv`; repeats of `allAR_1column.txt` masked | the same classes of the partition minus those repeats |
| introns | `chrom<chr>_genes_merged.tsv`; `mrna`, `cds` and the repeats of `exons_allAR_1column.txt` masked | `introns` intervals of the partition minus those repeats |
| intronsAR | each protein-coding gene span; everything except the repeats of `focalAR_1column.txt` masked | focal repeats inside the `introns` intervals (decision 2) |
| proximal5IG, proximal3IG, distalIG | the three tables in `intergenic_coordinates/`; repeats of `allAR_1column.txt` masked | the classes of `intergenic_coords.build_intergenic` minus those repeats |
| intergenicAR | `chrom<chr>_intergenic.tsv`; everything except focal repeats masked | the intergenic sequence intersected with the focal repeats |
| other | not extracted | every position in none of the regions above (decision 3) |

Where `Dust` is used (checked against the list files on disk, 2026-12-07):

- `allAR_1column.txt` and `exons_allAR_1column.txt` hold the same twelve repeat types, `Dust`
  included; the second only adds `mrna` and `cds`. So `Dust` is removed from utr5, utr3, introns,
  proximal5IG, proximal3IG and distalIG.
- `focalAR_1column.txt` holds LINE, SINE, Type II Transposons and LTRs only. `Dust` does not define
  intronsAR or intergenicAR; a `Dust` stretch inside a focal repeat stays in them as part of that
  repeat.
- cds is extracted without a repeat list, so `Dust` inside cds stays cds.
- Every other `Dust` position (in a UTR, an intron or intergenic sequence, outside a focal repeat)
  falls in `other`.

Each region reads its own list file, so the blocks follow the files if a list changes.

## Decisions

Each was taken by the user; the choice and its date are recorded under it.

1. **cds gene set.**
   - A: the canonical CDS of every protein-coding gene, as in `genic_coords`.
   - B: only the genes with a file in `cds/alldata_chrm<chr>`, the set the constraint was fitted on.
   - Decision: **A, taken 2026-12-07.** All protein-coding genes.
2. **intronsAR.** The extraction did not remove exons and handled overlapping genes separately, so
   some positions were extracted twice.
   - A: focal repeats inside the `introns` intervals only. Each position is counted once and no exon
     sequence enters.
   - B: focal repeats anywhere in the merged gene spans, closer to what was extracted.
   - Decision: **A, taken 2026-12-07.** Only focal repeats in introns.
3. **What the 1.34e-8 average is taken over.** The earlier method averaged over the eight regions
   that enter U_obs.
   - A: average over every counted position of chromosomes 1-22 and X, including `intergenicAR` and
     `other`.
   - B: keep averaging over the eight regions.
   - Decision: **A without chromosome X, taken 2026-12-08.** The 1.34e-8 average is taken over every
     counted position of chromosomes 1-22: all ten regions, `intergenicAR` and `other` included.
     The positions of chromosome X do not enter the average.
     **Chromosome X is also left out of U_T across the whole genome (user, 2026-12-08):** `ud
     mutability` reads the tables of chromosomes 1-22 only (`regions.AUTOSOMES`), so the mutation
     rates, region lengths, U_T and the U_obs built on them hold no X position. `chrmX.csv` stays on
     disk and is not read. The constraint that U_T is multiplied by is also used for chromosomes 1-22
     only, so U_obs holds no X at all.
4. **Strand.** The Oman model is not strand-symmetric (the rates of ACG and CGT differ by about 1%).
   The earlier method counted cds on the coding strand and every other region on a mix of both
   strands.
   - A: plus strand everywhere.
   - B: reverse-complement cds and UTR blocks of minus-strand genes.
   - Decision: **B, taken 2026-12-07.** cds, utr5 and utr3 blocks of minus-strand genes are read in the
     gene's direction (reverse-complemented); every other region is read on the plus strand. So
     every cds and UTR block carries the strand of its gene.
     Blocks where genes on both strands overlap have no single direction (strand 0). **Rule, taken
     2026-12-07 once the size of the overlap was known (0.0106% of the genome, 1.15% of utr3):** a
     strand-0 block is read on the strand the Human genome sequence is recorded on, the plus strand,
     and its trinucleotides are counted like those of any other block. It is one block, so each of
     its positions is counted once, not once per gene.
5. **Output file.**
   - Decision: **taken 2026-12-07.** One file per chromosome, `$DATA/human_triplets/chrm<chr>.csv`,
     one row per region with the columns `Region, Chromosome, n_blocks, length, n_triplets` followed
     by the 64 trinucleotides. `n_triplets` is the number of windows counted, which with decision 6B
     is the length minus two per block.
6. **The two ends of a block.** A window of three bases that stays inside a block of length L gives
   L - 2 trinucleotides: the first and the last base of the block are never the middle of a window.
   Repeats cut the regions into many short blocks (on chromosome 21 the typical uninterrupted stretch
   is 150 to 270 bases, 58 for `utr5`), so this leaves roughly 1% of the bases of most regions
   without a trinucleotide, and about 3% for `utr5`.
   - A: let the window read one base beyond each end of the block. A block of length L then gives L
     trinucleotides, one per base.
   - B: keep the window strictly inside the block (L - 2 trinucleotides). The length of the block is
     still L, so U_T is the mean mutability of the counted windows times the full length.
   - Decision: **B, taken 2026-12-07.** The window stays inside the block. Each block contributes
     L - 2 trinucleotides (none if L < 3) and its full length L.
7. **The constraint and the U_obs rule, taken 2026-12-08.**
   - U_obs is computed per region and chromosome first: the constraint of a region on a chromosome
     times the U_T of the same region on the same chromosome. The estimate is the sum of these
     products. The earlier method multiplied the mean constraint of a region by its summed U_T.
   - A negative constraint is counted as 0, so the U_obs of that region on that chromosome is 0.
   - Chromosomes 1-22 only: the X rows of the constraint table are not used.
   - The constraint is the one measured against the quality-aligned intergenicAR (sp_score filter,
     window 60, threshold 0.5), trinucleotide model. Per region it is 0.006 to 0.016 lower than the
     constraint against the stage 4 intergenicAR fit.
   - The mean and SEM of the constraint follow the same rule (chromosomes 1-22, negative values
     at 0), so the constraint figure and U_obs use the same values. One function holds the rule,
     `constraint.used_constraint`.
   - Open: the single-nucleotide model has no fit of the quality-aligned alignment, so the
     single-nucleotide bars of the constraint figure are still measured against the stage 4 fit
     (`docs/todo.md`).
8. **Names, taken 2026-12-08.** The method is called "U_T across the whole genome" and every table
   and figure of it carries the label `_UTwholegenome` before the extension
   (`mutability.LABEL`), so the tables of the earlier method are not overwritten.

## Chunks

### Chunk 1: split one chromosome into blocks per region

`src/estimating_ud/triplet_coords.py`. It works with positions only; no sequence is read.

- `load_repeats` reads the repeat positions of one chromosome for each list file
  (`allAR_1column.txt`, `exons_allAR_1column.txt`, `focalAR_1column.txt`) through the annotation
  query `eti` itself uses, so the coordinate convention is the one used when the alignments were
  masked.
- `build_blocks` takes the genic regions from `genic_coords.build_partition` and the intergenic
  regions from `intergenic_coords.build_intergenic`, then applies the repeat rule of each region
  from the table above with `merge`, `subtract` and `intersect` of `genic_coords.py`. `other` is the
  chromosome minus every region.
- Each region is returned as a sorted list of blocks, `[start, stop)` on the plus strand, each with
  the strand its sequence is to be read on (`Block`). Touching pieces of the same region are one
  block, except that cds and UTR pieces of genes on different strands stay separate blocks.
- `stranded_blocks` gives every cds, utr5 and utr3 block the strand of its gene: 1, -1, or 0 where
  genes on both strands give the same position to the same region. Strand 0 is decided position by
  position: a stretch is cut where the strand changes.
- `check_blocks` refuses the blocks unless the regions share no position and together are the whole
  chromosome.
- `chromosome_blocks` does all of this for one chromosome of the install. `python -m
  estimating_ud.triplet_coords` prints the sizes per region (about three minutes and 4.3 GB for
  chromosomes 1-22 and X).

Tests: `tests/triplet_coords/test_triplet_coords.py`, on a synthetic annotation (a gene on each
strand, overlapping genes, a repeat that crosses a region boundary, a repeat type that is in one
list and not in another).

Checked 2026-12-07: for chromosome 22 the regions add up to 50,818,468, the chromosome length, and
the same holds for each of chromosomes 1-22 and X. These sizes still include `N`, which chunk 3 cuts
out.

Strand-0 overlap, chromosomes 1-22 and X (genome without `N`: 2,911,224,070 bases):

| Region | Strand-0 blocks | Strand-0 bases | Share of the region | Share of the genome |
| --- | --- | --- | --- | --- |
| cds | 19 | 1,429 | 0.0042% of 33,679,960 | 0.00005% |
| utr5 | 33 | 3,007 | 0.091% of 3,320,654 | 0.0001% |
| utr3 | 1,100 | 303,973 | 1.15% of 26,473,826 | 0.0104% |
| total | 1,152 | 308,409 | 0.49% of the three together | 0.0106% |

### Chunk 2: check the blocks against the constraint data

`scripts/check_blocks_against_fragments.py`: a check, not a pipeline step. Raw fragment names carry
Human coordinates (`homo_sapiens:21:<start>-<end>:<strand>`, 0-based, minus-strand records
reverse-complemented), so the unmasked Human bases of each fragment can be placed on the genome. It
was run on 2026-12-07 for chromosomes 21 and 22 (under a minute; `--list <file>` writes the stretches
outside the blocks, one per row, with the reason). It is the evidence that the regions of chunk 1 are
the ones the constraint used.

What the check establishes, for both chromosomes:

- **Placement.** Every unmasked Human base of every record on the chromosome equals the genome base
  at the position its name gives (69.3 million bases compared, none differing), and no record has a
  length other than stop minus start. The length of every `human_seq.fa` (16 of 16) equals the
  number of unmasked Human bases in the fragments with exactly one Human record.
- **utr5, utr3, introns, proximal5IG, proximal3IG, distalIG.** No unmasked base lies outside the
  blocks of its region, and no masked base lies inside them. Within the fragments, the blocks are
  exactly the positions the extraction left unmasked. This also confirms the `introns` intervals of
  `build_partition` and the repeat coordinates read by `triplet_coords.py`.
- **cds.** The Human sequence of all 609 files (206 and 403) equals the coding pieces cut out of the
  genome and joined in the gene's direction.
- **intronsAR, intergenicAR.** No masked base lies inside the blocks. Unmasked bases do lie outside
  them, and all are explained by one of two reasons; none is left unexplained.

The two reasons (bases in the fragments with one Human record, the ones `human_seq.fa` and the
filtering stage use):

| Reason | intronsAR chr 21 | intronsAR chr 22 | intergenicAR chr 21 | intergenicAR chr 22 |
| --- | --- | --- | --- | --- |
| Focal repeat inside an exon (decision 2A leaves these out) | 49,027 | 159,528 | 0 | 0 |
| Record with no focal repeat, left entirely unmasked | 85,308 | 148,438 | 4,538 | 23,678 |
| Share of `human_seq.fa` that the second row is | 1.38% | 1.63% | 0.05% | 0.34% |

The second reason is a behaviour of the extraction, not of the blocks. With `--mask_shadow`, a Human
record that contains no focal repeat should come out entirely masked. It comes out entirely unmasked,
because `cogent3` `Sequence.with_masked_annotations` returns the sequence unchanged when it finds no
feature, also with `shadow=True`. All 199 such records in the two chromosomes are unmasked from end
to end. So the extracted `intergenicAR` (the neutral reference) and `intronsAR` hold some sequence
that is not ancestral repeat: for `intergenicAR` mostly proximal intergenic sequence, for `intronsAR`
coding sequence, UTR and intron sequence (on chromosome 21, 30,639 coding bases over all fragments).
The blocks do not have this problem. It affects the constraint data and is not fixed here; it is
written up in `docs/todo.md` ("`--mask_shadow` leaves a record with no focal repeat entirely unmasked").

**Decision, taken 2026-12-07:** U_T across the whole genome counts `intronsAR` and `intergenicAR` on
the blocks as defined in chunk 1 (focal repeats only). The extra sequence in the extracted fragments
is not added to the blocks.

`intronsAR` was also extracted per gene, so positions in overlapping genes appear twice: 580,841
bases on chromosome 21 and 654,997 on chromosome 22 are unmasked in more than one record. The blocks
count each position once.

Share of the blocks (A, C, G and T only) that the fragments do not cover. The first number is what
the genome count gains over `human_seq.fa`; the second leaves out the fragments that `ud human-seq`
skips because they hold several Human records.

| Region | chr 21: not in `human_seq.fa` | chr 21: in no fragment | chr 22: not in `human_seq.fa` | chr 22: in no fragment |
| --- | --- | --- | --- | --- |
| utr5 | 2.9% | 0.9% | 4.4% | 3.0% |
| utr3 | 4.8% | 1.6% | 2.2% | 1.2% |
| introns | 2.5% | 0.6% | 1.6% | 1.1% |
| intronsAR | 2.2% | 0.6% | 1.3% | 1.0% |
| proximal5IG | 4.9% | 0.4% | 8.6% | 4.5% |
| proximal3IG | 6.5% | 3.1% | 11.2% | 6.1% |
| distalIG | 22.0% | 9.5% | 29.5% | 18.5% |
| intergenicAR | 20.8% | 10.5% | 24.8% | 16.6% |

cds genes without a file in `cds/alldata_chrm<chr>` (decision 1A counts them, the constraint did not):

| | chr 21 | chr 22 |
| --- | --- | --- |
| Protein-coding genes with a canonical CDS | 221 | 447 |
| Genes without a file | 15 | 44 |
| Their coding bases, summed over genes | 11,229 | 53,860 |
| cds block bases in no gene that has a file | 6,271 of 317,821 (2.0%) | 34,002 of 694,854 (4.9%) |

### Chunk 3: the table and the length of one block

`src/estimating_ud/triplet_counts.py`.

- `open_sequences` reads one Human chromosome from `install/genomes/homo_sapiens/genome-seqs.c3h5u`
  with `cogent3_h5seqs`, on the plus strand. Chunk 2 compared 69.3 million bases read this way with
  the raw fragments.
- Only upper-case A, C, G and T count as bases. `split_at_unknown` cuts every block at anything else
  (`N` in the install), so a block holds bases only and `N` belongs to no region.
- `count_block` returns the trinucleotide table and the length of one block. A cds, utr5 or utr3
  block of a minus-strand gene (strand -1) is reverse-complemented before counting (decision 4);
  every other block, the strand-0 blocks included, is counted as stored, on the plus strand.
- The window of three bases slides one base at a time and stays inside the block (decision 6): a
  block of length L gives L - 2 trinucleotides, none if L < 3, and its full length L.
- A strand-0 block that touches a block of strand 1 or -1 stays a separate block, so the two windows
  across each such boundary are not counted, as at any other block end.

Tests: `tests/triplet_coords/test_triplet_counts.py`, on short made-up sequences with the counts
worked out by hand (a block of length 1, 2 and 3, a block next to an `N`, a block at each end of the
chromosome, two blocks of different regions side by side, a minus-strand cds block, a minus-strand
intron block, which is not reversed, and a strand-0 block).

Checked 2026-12-07 on chromosome 22 (2.6 seconds for all blocks): every A, C, G and T of the
chromosome is in exactly one block (39,159,777 bases), no `N` is in a block, and the strand-0 blocks
hold the 246 cds, 15 utr5 and 4,213 utr3 bases found in chunk 1, each counted once.

### Chunk 4: counts per region and chromosome

`ud human-triplets --chrm <chr>` (`src/estimating_ud/by_chromosome/human_triplets.py`; wrapper
`scripts/slurm/by_chromosome/03c_human_triplets.sh`, `--array=1-23`, 10 GB and 30 minutes per task).

- `triplet_counts.count_chromosome` applies chunk 3 to every block of chunk 1 and adds the tables
  and the lengths of all blocks of the same region. It refuses to return them unless the lengths of
  all regions add up to the number of A, C, G and T of the chromosome: the blocks being disjoint,
  every base was then counted exactly once.
- The stage writes `$DATA/human_triplets/chrm<chr>.csv` (decision 5): one row per region, in the
  order of `triplet_coords.REGIONS`, with `Region, Chromosome, n_blocks, length, n_triplets` and the
  64 trinucleotides in the order of `triplet_counts.TRINUCLEOTIDES`. `n_blocks` counts the blocks
  after they are cut at `N`; `length` is the number of bases and `n_triplets` the number of windows
  counted.

Tests: `tests/by_chromosome/test_human_triplets.py`.

Run of 2026-12-07, checked 2026-12-08 (job 24991939, 23 tasks, all COMPLETED with empty `.err`
logs; the largest task used 2.8 GB and took 38 seconds):

- `$DATA/human_triplets/` holds `chrm1.csv` ... `chrm22.csv` and `chrmX.csv`. Each has the 10
  regions in order and 69 columns, its 64 counts add up to `n_triplets`, and its `length` column
  adds up to the chromosome length minus its `N`. For chromosome 22 that is 39,159,777, the
  chromosome length (50,818,468) minus its `N` (11,658,691).
- Over the 23 chromosomes: 2,911,224,070 bases, the genome without `N` of chunk 1, and
  2,890,589,355 trinucleotides.

`03b_human_seq.sh` and `ud human-seq` stayed until 2026-12-17, when the user had them removed (chunk 6, step 12).

### Chunk 5: mutation rates, U_T and U_obs

In symbols, for region r and chromosome c (1 to 22), with k the constant of decision 3:

    mean_mutability[r,c] = sum over the 64 trinucleotides of count x relative mutability
                           / number of trinucleotides counted
    k                    = 1.34e-8 / (sum over r and c of mean_mutability[r,c] * length[r,c]
                                      / sum over r and c of length[r,c])        (all ten regions)
    mu[r,c]              = k * mean_mutability[r,c]
    U_T[r,c]             = 2 * mu[r,c] * length[r,c]         (decision 6B: the length, not the windows)
    constraint[r,c]      = max(0, value in the quality-aligned constraint table)
    U_obs[r,c]           = constraint[r,c] * U_T[r,c]
    U_obs                = sum over r and c of U_obs[r,c]

    share of length[r] = sum over c of length[r,c] / sum over r and c of length[r,c]
    share of U_T[r]    = sum over c of U_T[r,c]    / sum over r and c of U_T[r,c]
    share of U_obs[r]  = sum over c of U_obs[r,c]  / U_obs
    constraint bar[r]  = mean over c of constraint[r,c]
    mutrate bar[r]     = mean over c of mu[r,c]

Except in the line of k, the sums over r run over the eight regions that have a constraint (`cds`,
`utr5`, `utr3`, `introns`, `intronsAR`, `proximal5IG`, `proximal3IG`, `distalIG`;
`regions.FIGURE_REGIONS`). `intergenicAR` and `other` enter the constant k only.

#### Mutability, mutation rate and U_T: `ud mutability`

`src/estimating_ud/by_chromosome/mutability.py`. It reads the chunk 4 tables of chromosomes 1-22 and takes
seconds.

1. **The model.** `oman_model.MUTABILITY_MODEL` holds the 64 trinucleotide rates of Oman et al.
   2022. `oman_model.relative_mutability` divides each by the mean of the 64, so a relative
   mutability of 1 is the average trinucleotide.
2. **Mean mutability of a region on a chromosome** (`mutability_table`), all ten regions.
   `sitesTimesMutability` is the sum over the 64 trinucleotides of count times relative mutability,
   `numb_motifs` the number of trinucleotides counted, `mean_mutability` the first divided by the
   second, and `numb_sites` the `length` column of the chunk 4 table. The function stops if the
   trinucleotides of the tables are not those of the model, if a table does not hold the ten
   regions in order, or if the 64 counts do not add up to `n_triplets`. The products are added with
   Python's built-in `sum` in the order of `triplet_counts.TRINUCLEOTIDES`; that reproduces the
   tables of 2026-12-08 to the last digit. Written to `mutability_motiflength3_UTwholegenome.csv`
   (`Region, Chromosome, sitesTimesMutability, mean_mutability, numb_motifs, numb_sites`; 220 rows).
3. **The constant k** (`normalizer_constant`). The mean mutability over every counted position is
   the mean of the 220 rows weighted by `numb_sites`; k is `mutability.PERSITE_MU`, which is
   `1.34 * 10**(-8)`, divided by it.
4. **Mutation rate and U_T** (`mutation_rates`). `mean_mutation_rate = k * mean_mutability` and
   `UT = 2 * mean_mutation_rate * numb_sites`. The length is used, not the number of trinucleotides
   counted, which is 0.7% below the length for the eight regions and 2.0% below for `utr5`. The
   function stops unless the mean rate over all ten regions, weighted by length, is 1.34e-8 and
   their U_T adds up to 2 x 1.34e-8 x the total length.
5. **The eight regions** (`figure_regions`). The rows of `intergenicAR` and `other` are dropped
   here; each of the eight regions must be on every chromosome (176 rows).
6. **Tables of the eight regions:**
   - `UT_perregion_perchromosome_motiflength3_UTwholegenome.csv` (`ut_perchromosome`):
     `Region, Chromosome, mean_mutation_rate, numb_sites, UT`. This is the table `ud uobs` reads.
   - `UT_perregion_motiflength3_UTwholegenome.csv` (`ut_perregion`): the sum of U_T over chromosomes
     and its share of the total.
   - `length_perregion_UTwholegenome.csv` (`length_perregion`): the sum of the length over
     chromosomes and its share of the total.
   - `average_mutrates_motiflength3_mean_sem_UTwholegenome.csv` (`mutrate_mean_sem`): the mean and
     SEM over the 22 chromosomes of the mutation rate. It is the plain mean of the chromosome
     values, not weighted by length (confirmed by the user; the length-weighted mean is 0.4% to 1.8%
     lower per region).

Notebook 04 shows these tables and plots the share of U_T and of the length per region.

#### The constraint: `ud constraint --neutral quality`

`src/estimating_ud/by_chromosome/constraint.py`. For the trinucleotide model it computes the ENS and the
constraint of every region and chromosome against the intergenicAR fit of the sp_score-filtered
alignment (`ud quality fit-spscore`, window 60, threshold 0.5; `docs/by_chromosome/pipeline_qualityaligned.md`).
It writes `trinuc_constraint_qualityneutral_window60_qualitythreshold0.5.csv`: 184 rows, eight
regions by chromosomes 1-22 and X, the constraint as computed. Two values are negative, both
`intronsAR`: chromosome 8 (-0.034) and chromosome 16 (-0.018).

`constraint.used_constraint` is the rule of decision 7: it drops the rows of X and adds the column
`Constraint_used`, the constraint with the negative values at 0. Two things go through it:

- `ud uobs`, below;
- the mean/SEM table of `ud constraint` (`constraint_mean_sem`), which notebook 02 plots. With the
  negative values at 0 the mean constraint of `intronsAR` is 0.0789, where the mean of the values
  as computed over the same 22 chromosomes is 0.0766; no other region changes by the rule.

Until 2026-12-08 this table was written by a stand-alone script, `scripts/uobs_quality_aligned.py`.
The command and the script were run side by side on that day (job 24997327), the tables came out
byte for byte the same, and the script was removed.

#### U_obs: `ud uobs`

`src/estimating_ud/by_chromosome/uobs.py`. It reads tables only and takes seconds.

1. **Per region and chromosome** (`per_chromosome`). The constraint table goes through
   `used_constraint` and is joined, one row to one row, with the U_T table of `ud mutability` on
   `Region` and `Chromosome` (both read with `Chromosome` as text). The function stops unless
   exactly 176 rows join (8 regions by 22 chromosomes). `Uobs = Constraint_used * UT`. Written to
   `Uobs_perregion_perchromosome_UTwholegenome.csv` (`Region, Chromosome, Constraint` as computed,
   `Constraint_used`, `UT`, `Uobs`).
2. **Per region** (`per_region`). `Constraint` is the mean over chromosomes of `Constraint_used`
   and `Mut_rates` the mean over chromosomes of the mutation rate (from the mean/SEM table), both
   plain means. `total_numb_sites`, `UT` and `Udregion` are sums over chromosomes, and
   `fraction_of_total_sites`, `UT_fraction` and `Udregion_fraction` their shares of the total over
   the eight regions. So in this table `Constraint` times `UT` is not `Udregion`, and twice
   `Mut_rates` times the length is not `UT`. The function stops if a share does not sum to 1 or if
   the U_T of a region is not the sum of the U_T that entered U_obs. Written to
   `Uobs_perregion_UTwholegenome.csv`.
3. **The totals** (`summary`). One row, written to `Uobs_summary_UTwholegenome.csv`: `Uobs`, the
   sum over all regions and chromosomes (the function stops if it differs from the sum of
   `Udregion`); `total_numb_sites`, the length of the eight regions; `sites_constraint_estimate`,
   the length of all ten regions, every position `ud human-triplets` counted on chromosomes 1-22;
   `fraction_of_sites_constraint_estimate`, the first divided by the second;
   `fraction_of_haploid_genome`, against 3.2e9
   (`uobs.HAPLOID_GENOME`); `mean_mutation_rate` of the eight regions, weighted by length; `UT`,
   their total U_T; and `Udregion_fraction_genic_noncoding`, the share of U_obs in `intronsAR`,
   `introns`, `utr3` and `utr5`.

Notebook 05 shows these tables and draws the two figures:

- `proportions_by_region_UTwholegenome.png`: per region, the constraint bar (`Constraint`) and the
  three shares.
- `mutrate_by_region_UTwholegenome.png`: per region, `Mut_rates`, with the axis label mu.

Tests of this chunk: `tests/by_chromosome/test_summary_tables.py` (the model, the normalisation, the five tables
of `ud mutability`, the three of `ud uobs`, the rule of `used_constraint`, and what each command
refuses).

#### Result

Chromosomes 1-22 (`Uobs_perregion_UTwholegenome.csv`; the two `intronsAR` values set to 0 are
chromosomes 8 and 16):

| Region | Mean constraint | Length | Share | U_T | Share | Mean mu | U_obs | Share |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| cds | 0.6148 | 32,375,843 | 1.8% | 1.214 | 2.5% | 1.883e-8 | 0.746 | 11.8% |
| introns | 0.1712 | 609,265,871 | 33.2% | 16.183 | 32.8% | 1.352e-8 | 2.782 | 44.0% |
| intronsAR | 0.0789 | 541,176,838 | 29.5% | 14.848 | 30.1% | 1.384e-8 | 1.249 | 19.7% |
| utr3 | 0.3170 | 25,449,351 | 1.4% | 0.696 | 1.4% | 1.381e-8 | 0.220 | 3.5% |
| utr5 | 0.5513 | 3,150,405 | 0.2% | 0.171 | 0.3% | 2.751e-8 | 0.095 | 1.5% |
| proximal5IG | 0.3227 | 20,556,262 | 1.1% | 0.682 | 1.4% | 1.675e-8 | 0.222 | 3.5% |
| proximal3IG | 0.1747 | 17,185,205 | 0.9% | 0.478 | 1.0% | 1.403e-8 | 0.085 | 1.3% |
| distalIG | 0.0560 | 587,109,623 | 32.0% | 15.047 | 30.5% | 1.304e-8 | 0.925 | 14.6% |
| total | | 1,836,269,398 | | 49.320 | | | **6.324** | |

From `Uobs_summary_UTwholegenome.csv`: the eight regions are 57.4% of 3.2e9 and 66.6% of the counted
positions of chromosomes 1-22 (2,756,331,041, all ten regions); their mean mutation rate, weighted
by length, is 1.3429e-8; 68.7% of U_obs is in the genic non-coding regions.

These numbers were first produced on 2026-12-08 by the notebooks, which held the calculation then.
`ud mutability` and `ud uobs`, written the same day, reproduce those seven tables byte for byte.

#### Comparison with the earlier method

Steps 1 to 4 were computed on 2026-12-08 from the tables of the earlier method
(`mutability_motiflength3.csv` per region and chromosome, and the two constraint tables); step 5 was
recomputed from the chunk 4 tables apart from the code that writes the tables, with the same result.

| Step | Sites (Gb) | U_T | U_obs |
| --- | --- | --- | --- |
| 1. 2026-11-30: `trinuc_constraint.csv`, mean constraint times summed U_T, `human_seq.fa` tables, with X | 1.895 | 50.79 | 7.17 |
| 2. the same with the quality-aligned constraint | 1.895 | 50.79 | 6.44 |
| 3. without chromosome X, the constant computed again | 1.816 | 48.66 | 6.00 |
| 4a. constraint times U_T per chromosome | 1.816 | 48.66 | 6.19 |
| 4b. negative constraints at 0 | 1.816 | 48.66 | 6.22 |
| 5a. U_T across the whole genome, the constant over the eight regions | 1.836 | 49.21 | 6.31 |
| 5b. U_T across the whole genome, the constant over all ten regions (the result) | 1.836 | 49.32 | 6.32 |

The reason for each change:

- **1 to 2, -0.73:** the quality-aligned neutral reference gives a lower constraint in every region.
- **2 to 3, -0.44:** chromosome X leaves: 79.5 Mb and its U_T.
- **3 to 4a, +0.19 (3.1%):** on balance the chromosomes that hold more of a region's U_T have the
  higher constraint, so the sum of products is above the mean constraint times the summed U_T.
- **4a to 4b, +0.03 (0.6%):** the two negative `intronsAR` constraints no longer subtract.
- **4b to 5a, +0.09:** U_T across the whole genome itself. Seven regions gain 2.0% to 6.3% of length
  (positions in no alignment block, fragments with several Human records, and for cds the genes
  without a one-to-one ortholog), which adds 0.17 to U_obs. `intronsAR` loses 5.2% of its length
  (decision 2A, positions extracted twice, and the records `--mask_shadow` left unmasked), which
  takes 0.08 away. The mutation rate per site of a region moves by -0.7% to +0.5% (no pasting,
  strand, block ends, other positions).
- **5a to 5b, +0.01 (0.22%):** the eight regions are slightly more mutable than `intergenicAR` and
  `other`, so normalising over all ten regions raises their rates by 0.22%.

For reference, U_T across the whole genome with the constraint of `trinuc_constraint.csv`
(chromosomes 1-22, same rule) gives a U_obs of 7.00.

#### Tables of the earlier method

Five tables in `results/tables/by_chromosome/using_sps_quality/` belong to the earlier method (U_T from `human_seq.fa`, chromosome X
included) and are written by nothing any more: `mutability_motiflength3.csv`,
`average_mutrates_motiflength3_mean_sem.csv`, `UT_perregion_motiflength3.csv`,
`length_perregion.csv` and `Uobs_qualityneutral_window60_qualitythreshold0.5.csv`. The last one is
the U_obs of step 2 above.

### Chunk 6: U_T on the sites in the trinucleotide model (`_sitesin_trinucmodel`)

Planned on 2026-12-08 with an AI assistant, at the user's request; the user said to implement it
the same day. It is the second method that this chunk used to leave undefined.
It is added beside U_T across the whole genome and replaces nothing: chunks 1 to 5, their command
`ud human-triplets` and every `_UTwholegenome` table and figure stay as they are, and nothing this
chunk writes has the same name.

There are then two methods to infer U_T:

- **U_T across the whole genome** (chunks 1 to 5, label `_UTwholegenome`): counts on the blocks of the
  Human genome.
- **U_T on the sites in the trinucleotide model** (this chunk, label `_sitesin_trinucmodel`): counts
  only on the Human sequence of the positions the trinucleotide model was fitted on, that is, the
  columns of `trinucleotide_filtered.fa`.

The two are reported together as bounds (decision 21): the first is the upper bound of U_T, the
second the lower bound.

#### The definition

1. **Which alignments.** The `eti` alignment fragments of every region in
   `<region>/alldata_chrm<chr>/`, kept only if they hold exactly one Human, one Chimpanzee and one
   Orangutan record (one-to-one). Gorilla records are ignored. This is the rule stage 3 applies
   through the renamer, which drops every other fragment.
2. **What a block is.** Inside one alignment, the columns are read in triplets from the first column
   (the frame of `omit_degenerates(motif_length=3)`); a trailing partial triplet is never read. A
   triplet is good when all nine of its characters (three columns by three species) are A, C, G or
   T; a gap (`-`), a masked base (`?`), an `N` or any other character in any species makes it bad.
   **A block is a run of consecutive good triplets**, ended by a bad triplet or the end of the
   alignment. A block is therefore always a multiple of three columns long, and holds no gap in any
   species, so its Human bases are consecutive bases of the genome. (The pieces a block is later cut
   into, at an exon junction in cds or at a change of strand in a UTR, need not be multiples of
   three; the lengths of the pieces add up to the length of the block.)
3. **What is counted.** In each block, the Human trinucleotides read by a window of three bases
   sliding one base at a time and staying inside the block (as decision 6B): a block of L bases gives
   L - 2 trinucleotides, in frame and out of frame, and its full length L.
4. **cds** (see "What the cds data holds" below): the raw cds files are unaligned, so there is no
   `eti` alignment. Each gene is aligned again exactly as stage 1 does it (`renamer_cds_unaligned`,
   `trim_stop_codons`, `progressive_align` codon model with the same guide tree), gene by gene and
   without concatenating, and the blocks are found on that codon alignment by the same rule. A cds
   block is then also cut wherever the Human coding sequence passes from one exon to the next
   (decision 11), so no window spans an exon junction.
5. **Strand** (decision 12): as decision 4. cds, utr5 and utr3 are read in the gene's direction;
   every other region is read on the plus strand. A fragment's Human record carries its strand in
   its name (`homo_sapiens:<chr>:<start>-<stop>:<strand>`, minus-strand records reverse-complemented),
   so the Human sequence of a block is turned to the plus strand where the record is minus, and for
   utr5 and utr3 then turned to the gene's direction where the gene is on the minus strand. Both
   turns are needed: the strand in a record name is that of the alignment block, not of the gene.
   The gene strand of a UTR block is decided position by position, exactly as in decision 4: the
   block is placed on the genome by the coordinates of its record, and each of its positions takes
   the strand of the utr5 or utr3 block of chunk 1 that holds it (`triplet_coords.stranded_blocks`:
   1, -1, or 0 where genes of both strands give the position to the same region). A block is cut
   where that strand changes, so no window spans the change, and a strand-0 piece is read on the
   plus strand. A UTR position that lies in no chunk 1 block of its region stops the stage (chunk 2
   found none on chromosomes 21 and 22). The `strand` column of the `genic_coordinates` tables is
   not used for this: it is 0 for a whole row as soon as UTRs of both strands touch anywhere in it.
   cds is already in the gene's direction.
6. **Positions held twice** (decision 13): counted as many times as the constraint data holds them.
7. **intronsAR and intergenicAR records that `--mask_shadow` left unmasked** (decision 14): kept, as
   the constraint data keeps them.
8. **Mutation rate and U_T** (decisions 9 and 10), chromosomes 1-22, X left out:

       mean_mutability[r,c] = sum over the 64 trinucleotides of count x relative mutability
                              / number of trinucleotides counted
       k_sites              = 1.34e-8 / (sum over r and c of mean_mutability[r,c] * length[r,c]
                                         / sum over r and c of length[r,c])    (the eight regions)
       mu[r,c]              = k_sites * mean_mutability[r,c]
       U_T[r,c]             = 2 * mu[r,c] * length[r,c]     (length: bases in the blocks of r on c)

9. **U_obs** (decision 15): as decision 7, with this U_T. `U_obs[r,c] = max(0, constraint[r,c]) *
   U_T[r,c]`, the constraint of `ud constraint --neutral quality`, summed over the eight regions and
   chromosomes 1-22.

Because the blocks are exactly the columns of the filtered alignments, the length of a region on a
chromosome is the `aln_length` of its constraint (stage 3 `_alnstat.txt` of `trinucleotide_filtered`):
U_T and the constraint are measured on the same positions. For this method the open item "Two
different definitions of number of sites" of `docs/todo.md` does not arise. The one exception is
cds, if stage 1 kept the genes of decision 19: this method leaves them out, so its cds length is
then below the `aln_length` of the cds constraint by the bases of those genes, which the stage
reports. On chromosomes 1-22 the filtered alignments of the eight regions hold 1,427,619,462 columns
(1.43 Gb; summed from the `_alnstat.txt` files on 2026-12-08), against 1,836,269,398 (1.836 Gb) in
U_T across the whole genome: 77.7%. So U_T and U_obs are expected to drop by about 22% before any
change of the mutation rate per site. Chromosome X (51,939,996 more columns) is not in these numbers
and in no calculation of this chunk.

#### Decisions, taken by the user on 2026-12-08

9. **The constant.** A new constant, `k_sites`, so that the filtered positions themselves average
   1.34e-8 (not the constant of U_T across the whole genome). It is taken over the eight regions
   (decision 17).
10. **The length.** U_T uses the filtered length (the bases in the blocks), not the length of U_T
    across the whole genome.
11. **cds exon junctions.** cds blocks are cut at exon junctions, as in U_T across the whole genome.
    The Human record of a raw cds file is the canonical coding sequence joined in the gene's direction
    (chunk 2, 609 of 609 files on chromosomes 21 and 22), so the i-th Human base of the alignment is
    base i of that coding sequence, also after `trim_stop_codons` (which only shortens the end) and
    after the alignment (which only adds gaps). The coding pieces are `merge(gene.cds)` from the
    annotation (`genic_coords.genes_from_connection`), taken in the gene's direction: in genome order
    for a plus-strand gene, in the reverse order and reverse-complemented for a minus-strand gene, as
    `scripts/check_blocks_against_fragments.py` joins them. The exon ends are the running sums of
    the lengths of the pieces in that order. A junction can fall inside a codon, so the pieces of a
    cut block need not be multiples of three. If the Human record of a gene is not equal to its
    joined coding pieces, the junctions cannot be placed: the stage stops, names the gene and writes
    no table for that chromosome, and the user decides what to do with it.
12. **Strand.** As decision 4 (point 5 above).
13. **Positions held twice.** Counted twice, as in the constraint data. This is already flagged in
    `docs/todo.md`: "intronsAR counts the positions of overlapping genes more than once" (measured on
    the raw fragments of chromosomes 21 and 22: 7.9% to 10.1% extra) and, in the same entry, the 6,692
    cds bases held by two genes (0.02%). That entry says the coordinate-defined classes hold each
    position once; for the blocks of this method this is measured in step 4 below, and the entry is
    extended if any other region holds a position twice.
14. **`--mask_shadow` records.** Kept (todo entry "`--mask_shadow` leaves a record with no focal repeat
    entirely unmasked").
15. **U_obs and figures.** U_obs is computed with this U_T, and all the figures are drawn again, from
    copies of the notebooks.
16. **Names.** Every table, figure, notebook and data file written by this chunk carries the label
    `_sitesin_trinucmodel`. Chromosome X stays out.

#### What the cds data holds (checked 2026-12-08, read-only)

All 18,358 raw cds files on chromosomes 1-22, X and Y (`cds/alldata_chrm<chr>/ENSG....fa`):

- **No gap (`-`) and no `?` in any record of any species.** The raw cds sequences are unaligned and
  unmasked; every gap in the cds alignment comes from `progressive_align`.
- Human records hold A, C, G and T only. The other species hold some `N`: Chimpanzee 3,627 in 35
  records, Orangutan 2,739 in 5, Gorilla 13,606 in 242 (Gorilla is not used). A codon with an `N` is
  a bad triplet (point 2).
- 15,990 files are one-to-one for the three species; 2,286 lack Chimpanzee or Orangutan and 82 hold a
  species twice. Only the first set can enter (point 1); the built-in check of step 3 confirms that
  this is what stage 1 kept.
- 8 of the one-to-one files have a Human coding sequence whose length is not a multiple of three.
  They are reported and not counted (decision 19).

#### What the non-cds check showed (chromosome 21, 2026-12-08, read-only)

For the eight non-cds regions, the rule of points 1 and 2 reproduces `trinucleotide_filtered.fa`
exactly: the block lengths add up to its `_alnstat.txt` length and the Human triplets are the same
set with the same counts. The order differed only because the probe read the files in another order
than the data store does; step 3 reads them in the order of the data store and compares exactly.
Some numbers:

| Region | Fragments | One-to-one | Filtered length | Blocks | Median block | Windows / length |
| --- | --- | --- | --- | --- | --- | --- |
| utr5 | 295 | 245 | 20,838 | 501 | 27 | 95.2% |
| utr3 | 214 | 176 | 214,743 | 4,140 | 33 | 96.1% |
| introns | 276 | 227 | 5,574,099 | 105,027 | 33 | 96.2% |
| intronsAR | 335 | 270 | 4,250,094 | 65,443 | 39 | 96.9% |
| proximal5IG | 166 | 143 | 180,834 | 3,569 | 30 | 96.1% |
| proximal3IG | 146 | 128 | 156,231 | 3,103 | 30 | 96.0% |
| distalIG | 284 | 190 | 6,278,742 | 108,788 | 36 | 96.5% |
| intergenicAR | 327 | 226 | 6,465,447 | 85,436 | 45 | 97.4% |

About 7% of the blocks are a single triplet (one window each). With decision 6B the windows cover
95% to 97% of the length, against about 99.3% in U_T across the whole genome; the bases without a
window of their own take the mean mutability of their region. The probe took about a minute for
chromosome 21 in plain Python; chromosome 1 is about eight times larger, so no faster path is needed.

#### Steps

0. **A fixed starting point.**
   - [x] Commit the work that is pending today (`src/estimating_ud/by_chromosome/uobs.py`,
         `tests/by_chromosome/test_summary_tables.py`, `results/tables/by_chromosome/using_sps_quality/Uobs_summary_UTwholegenome.csv` and the
         rest of `git status`), when the user says to, before any code of this chunk is written.
         Step 10 compares the `_UTwholegenome` tables with this commit.
1. **Block finder** (new module `src/estimating_ud/blocks_sitesin_trinucmodel.py`).
   - [x] A function that takes the three aligned sequences of one alignment and returns its blocks
         (start and stop column).
   - [x] A function that takes a raw fragment file and returns its Human blocks, each with its place
         on the genome (from the record name) and its sequence oriented by point 5, or nothing if
         the fragment is not one-to-one. utr5 and utr3 blocks are cut where the strand of
         `triplet_coords.stranded_blocks` changes.
   - [x] For cds: align one gene as stage 1 does, find the blocks, and cut them at the exon junctions
         of decision 11. The apps are imported from `by_chromosome/align_cds.py`, not built again, so that
         module's `numpy.seterr(divide="ignore")` is in effect (without it `progressive_align` can
         stop with `FloatingPointError`); `omit_degenerates` and `concat` are left out.
   - [x] Tests (`tests/triplet_coords/test_blocks_sitesin_trinucmodel.py`) on short made-up
         alignments with the answer worked out by hand:
         - a gap, a `?` and an `N` in each species in turn; the frame starting at the first column; a
           trailing partial triplet; a block of one triplet;
         - a fragment with two Human records and one missing a species (both dropped); a fragment
           with a Gorilla record (used, Gorilla ignored); a fragment named with a `-0` / `-1` suffix;
         - a minus-strand intron record (turned to the plus strand);
         - a utr5 fragment of a minus-strand gene whose record is on the plus strand, and one whose
           record is on the minus strand (both read in the gene's direction);
         - a UTR block that runs from a stretch of one strand into a strand-0 stretch (cut there, the
           strand-0 part read on the plus strand);
         - a cds gene on the plus strand with an exon junction inside a block;
         - a cds gene on the minus strand whose exon junction falls inside a codon (after the first
           and after the second base of the codon), with the pieces in the gene's direction;
         - a cds gene whose Human record differs from the annotation (the stage stops and names it);
         - a decision 19 gene (reported, in the check of step 3, not in the counts).
2. **Counting** (reusing `triplet_counts.count_block` on each oriented Human block).
   - [x] Add the tables and lengths of all blocks of a region, and keep the number of blocks and of
         fragments used.
3. **Built-in check: the blocks are the filtered alignment, exactly.** The fragments (for cds, the
   genes) are read in the order of the data store, the order in which stage 1 and stage 3
   concatenated them. Before any block is cut at an exon junction or a strand change, and before
   any sequence is turned to another strand:
   - [x] the columns of the blocks of each fragment, in the three species, are compared with the next
         stretch of the same length of `<region>/chrm<chr>/trinucleotide_filtered.fa`, and must be
         identical;
   - [x] the total must be the length in `trinucleotide_filtered_alnstat.txt`, with nothing left over
         in the file;
   - [x] for cds the comparison is made with every gene, the decision 19 genes included; only then
         are those genes taken out of the counts (if stage 1 dropped them they have no blocks and
         nothing is taken out).
   - [x] On the first difference the stage stops: it names the region, the fragment or gene and the
         column, and writes no table for that chromosome (no partial table).
   - [x] Tests: the check passes on a synthetic region, and fails with that message when one base of
         the filtered file is changed and when a fragment is missing from it.
4. **Positions held twice** (decision 13). On chromosomes 21 and 22, place every block on the genome
   (record coordinates; for cds the exon map) and report per region the bases held by more than one
   block. Add the numbers to the todo entry "intronsAR counts the positions of overlapping genes more
   than once", extended to any other region where they are not 0. Nothing is removed from the counts.
5. **Stage and command.**
   - [x] `src/estimating_ud/by_chromosome/triplets_sitesin_trinucmodel.py` with `run(chrm, data_root)`, new
         command `ud triplets-sitesin-trinucmodel --chrm <chr>`, path helper in `regions.py`.
   - [x] It writes `$DATA/human_triplets_sitesin_trinucmodel/chrm<chr>.csv`: one row per region (the
         eight regions; no intergenicAR, decision 17, and no `other`), columns `Region, Chromosome,
         n_fragments, n_blocks, length, n_triplets` and the 64 trinucleotides. The folder
         `$DATA/human_triplets/` of U_T across the whole genome is not touched.
   - [x] The log lists the decision 19 genes of the chromosome (gene id, coding length, and the bases
         they would have added).
   - [x] SLURM wrapper `scripts/slurm/by_chromosome/03d_triplets_sitesin_trinucmodel.sh`, `--array=1-22` (task 23,
         chromosome X, is not submitted), 8 GB and 2 hours per task. Expected for chromosome 1: about
         8 minutes for the non-cds regions (chromosome 21 took one minute in plain Python and
         chromosome 1 is about eight times larger) and about 7 minutes for the 1,903 cds files (40
         genes took 8.5 seconds).
6. **Mutation rates and U_T, with the label passed everywhere.** Today the label is one fixed value
   (`mutability.LABEL = "UTwholegenome"`), and `ud uobs` finds the U_T it reads through it. If the new
   option only changed the names of the outputs, `ud uobs` would read the U_T across the whole genome
   and write it under the new label without any error. So:
   - [x] `mutability.table_paths`, `mutability.mutability_table` and `mutability.run` take which sites
         are meant as an argument, and from it the label, the folder of the count tables and the list
         of regions the tables must hold (ten for the whole genome, eight here). Nothing reads a
         module-level label any more.
   - [x] `ud mutability --sites wholegenome|sitesin_trinucmodel` (default `wholegenome`). With
         `sitesin_trinucmodel` it reads the step 5 tables, computes `k_sites` (decision 9, over the
         eight regions, decision 17) and writes, in `results/tables/by_chromosome/`:
         `mutability_motiflength3_sitesin_trinucmodel.csv`,
         `average_mutrates_motiflength3_mean_sem_sitesin_trinucmodel.csv`,
         `UT_perregion_perchromosome_motiflength3_sitesin_trinucmodel.csv`,
         `UT_perregion_motiflength3_sitesin_trinucmodel.csv`,
         `length_perregion_sitesin_trinucmodel.csv`.
7. **U_obs.**
   - [x] `uobs.table_paths` and `uobs.run` take the same argument, and read the U_T tables of that
         label only. `ud uobs --sites wholegenome|sitesin_trinucmodel` (default `wholegenome`). With
         `sitesin_trinucmodel` it reads the step 6 U_T and the same constraint table as today, and
         writes `Uobs_perregion_perchromosome_sitesin_trinucmodel.csv`,
         `Uobs_perregion_sitesin_trinucmodel.csv` and `Uobs_summary_sitesin_trinucmodel.csv`.
   - [x] Test: with only the `_UTwholegenome` tables in the folder, `ud uobs --sites
         sitesin_trinucmodel` stops with an error naming the missing table, and writes nothing.
   - [x] `Uobs_summary_sitesin_trinucmodel.csv` has no `sites_constraint_estimate` and no
         `fraction_of_sites_constraint_estimate` column (decision 20).
8. **Notebooks and figures.**
   - [x] Copies `notebooks/by_chromosome/04_summarystats_mutability_sitesin_trinucmodel.ipynb` and
         `notebooks/by_chromosome/05_Ud_estimation_sitesin_trinucmodel.ipynb`. Each sets the sites once, in its
         first code cell, and takes every table path and every figure name from it, so no
         `_UTwholegenome` name is left in a copy (notebook 05 has the two figure names written out
         today). They write `results/figures/by_chromosome/using_sps_quality/proportions_by_region_sitesin_trinucmodel.png` and
         `results/figures/by_chromosome/using_sps_quality/mutrate_by_region_sitesin_trinucmodel.png`. Notebooks 04 and 05 themselves
         change only as far as `table_paths` needs its new argument. Notebook 02 is not copied
         (decision 18).
9. **Comparison.**
   - [x] `results/tables/by_chromosome/using_sps_quality/UT_methods_comparison_sitesin_trinucmodel.csv`: per region and in total,
         the length, mean mutation rate, U_T and U_obs of both methods, and the share of the length
         of U_T across the whole genome that the filtered positions are. The reason for each
         difference is written below this chunk, as chunk 5 did: the length (positions outside the
         filtered alignment), the constant (`k_sites` against `k`), and the mutation rate per site
         (which trinucleotides the filtered positions hold).
10. **Tests and run.**
    - [x] `pytest` passes, the new tests included (289 passed, 2026-12-08).
    - [x] The defaults write what they wrote before: after `ud mutability` and `ud uobs` with no
          `--sites`, `git diff --exit-code -- 'results/tables/by_chromosome/*_UTwholegenome.csv'` finds no
          difference from the commit of step 0. A test also checks, on the synthetic tables, that
          the default and `--sites wholegenome` give the same files.
    - [x] Run chromosomes 21 and 22 by hand, after checking the memory headroom of the session job.
    - [x] Submit the array for chromosomes 1-22, only after asking the user (job 25000224).
    - [x] Check the logs, then run `ud mutability --sites sitesin_trinucmodel`, `ud uobs --sites
          sitesin_trinucmodel` and the two notebook copies.
11. **Documents.**
    - [x] `CLAUDE.md`: remove the sentence that says the raw `eti` output in
          `<region>/alldata_chrm<chr>/` can be tarred and deleted once stages 1-3 and `human-seq`
          have run, and say that these folders are an input of `ud triplets-sitesin-trinucmodel` and
          must be kept. The same in any other document that says so.
    - [x] Say in the documents which method feeds the reported U_d: both, as upper and lower bound
          (decision 21). `docs/by_chromosome/pipeline_summary.md`,
          section 6, still shows the values of the earlier method (7.17) with a note that says so.
    - [x] Update `CLAUDE.md`, `README.md`, `docs/by_chromosome/pipeline_constraint_estimates.md`,
          `docs/by_chromosome/pipeline_summary.md` and the diagram text so they describe both methods. Done on
          2026-12-08 for U_T across the whole genome and its commands.
    - [x] `docs/todo.md`: revise "Two different definitions of number of sites": the gap remains and
          widens for U_T across the whole genome, and does not arise for this method.
12. **What is left of the earlier method.** This method does not use `human_seq.fa`. `stages/human_seq.py`,
    `gethumanseq_cds_unaligned`, `gethumanseq_noncds_aligned`, `number_of_motifs`, `human_seq_fasta`,
    the `human-seq` command, `03b_human_seq.sh` and their tests stay. This chunk does not decide
    whether they can go; that is for the user, once this chunk is done.
    Decided 2026-12-17 (user): all of them were removed but `number_of_motifs`, and the
    `human_seq.fa` and `human_seq_alnstat.txt` files were deleted from the data store. The code is
    in git history up to commit ad30b41.

Already done in this chunk: decided 2026-12-08, `scripts/uobs_quality_aligned.py` is removed. Its
constraint tables are written by `ud constraint --neutral quality` and its U_obs step, on the tables
of the earlier method, is dropped; U_obs is `ud uobs`.

#### Review of this plan (2026-12-08)

A second AI agent, with no part in writing the plan, checked it against the code and against a
small sample of the data (read-only). The user took its points on the same day; they are built into
the text above:

- The label was not passed to the functions that find the tables, so the new U_obs could have been
  computed from the U_T across the whole genome without an error (steps 6 to 8).
- The strand of a UTR block was to come from the `strand` column of the coordinate tables, which is
  0 for a whole row as soon as UTRs of both strands touch anywhere in it: 1,535,864 bases of utr3 on
  chromosomes 1-22 (4.8%), against the 303,973 (chromosomes 1-22 and X) of the rule of decision 4,
  which decides position by position. Point 5 now uses the rule of decision 4.
- The filtered length quoted, 1.48 Gb, included chromosome X; without it, 1.43 Gb.
- The check of step 3 can compare exactly and in order, not only lengths and sets of triplets. The
  agent aligned 33 cds genes of chromosome 21 again and all were identical to the stage 1 file in
  the three species.
- The exon map of cds needed its direction, what happens to a gene that does not match, and tests
  with a junction inside a codon (decision 11, step 1).
- "The default writes what it writes today" had nothing fixed to compare with (steps 0 and 10).
- The raw fragments become a lasting input (step 11).

What it confirmed: `omit_degenerates(motif_length=3)` keeps a triplet only if all its characters are
A, C, G or T, reads triplets from the first column and drops a trailing partial one; the renamer
drops a fragment with a species twice or missing and ignores Gorilla, so the one-to-one rule is what
stage 3 keeps; every utr5 and utr3 fragment name of chromosome 21 matches one row of its coordinate
table; the strand in a record name is that of the alignment block, not of the gene, so both turns of
point 5 are needed; the installed cogent3, numpy and scinexus are those stages 1, 3 and 4 ran with;
the formulas of point 8 are those of `normalizer_constant` and `mutation_rates`.

#### Questions A to C, answered by the user on 2026-12-08

- **A. Which regions set `k_sites`: the eight regions only** (decision 17). intergenicAR is not
  counted by this method at all. (Proposed and rejected: the eight regions plus the stage 3
  intergenicAR. The quality-aligned intergenicAR could not have been used either way: before its
  sp_score windows it drops single columns, `omit_degenerates` with `motif_length=1` and
  `omit_gap_pos`, so its triplets are not consecutive triplets of the `eti` alignment.)
- **B. Notebook 02: not copied** (decision 18). Its constraint figure does not depend on U_T.
- **C. The 8 cds genes whose Human coding length is not a multiple of three: reported, not
  included** (decision 19). Their blocks are not counted, whatever stage 1 did with them. The stage
  writes their gene ids and coding lengths to its log, and step 3 accounts for them.

#### Question D, answered by the user on 2026-12-08

- **D. The share of counted positions that have a constraint is not computed in this method**
  (decision 20). In U_T across the whole genome, `fraction_of_sites_constraint_estimate` is the
  length of the eight regions divided by the length of everything that was counted (the eight
  regions, intergenicAR and `other`): 66.6%. Here only the eight regions are counted, so the same
  division is the eight regions by themselves, always 1. `Uobs_summary_sitesin_trinucmodel.csv`
  therefore has no `sites_constraint_estimate` and no `fraction_of_sites_constraint_estimate`
  column; its other columns are those of the whole-genome summary. Its `mean_mutation_rate` is
  1.34e-8 exactly, because `k_sites` is chosen to make it so. The comparison table of step 9 gives
  the share of the whole-genome length that the filtered positions are.

#### Decision 21, taken by the user on 2026-12-08, after the implementation

- **21. The two methods are an upper and a lower bound for U_T.** U_T across the whole genome is the
  upper bound: it counts every annotated position of a region, and so gives the positions with no
  filtered alignment the constraint measured on the others. U_T on the sites in the trinucleotide
  model is the lower bound: it counts only the positions the constraint was measured on, as if the
  others added nothing. U_obs has the same two bounds. The documents say this
  (`docs/by_chromosome/pipeline_constraint_estimates.md`, `docs/by_chromosome/pipeline_summary.md`, `README.md`, `CLAUDE.md`,
  `docs/todo.md`). Two things to keep in mind when the bounds are quoted: they are bounds on which
  positions are counted, with nearly the same mean mutation rate per site (1.3429e-8 and 1.34e-8
  over the eight regions); and the positions that intronsAR holds twice (decision 13) raise the
  lower bound slightly.

#### Note for the user, written at the user's request on 2026-12-08

In the user's words: "I need to go back in the whole genome U_T estimate and get 1.3429e-8 across
the 8 regions." The number is the mean mutation rate of the eight regions in U_T across the whole
genome, weighted by length (`mean_mutation_rate` in `Uobs_summary_UTwholegenome.csv`); it is above
1.34e-8 because there the 1.34e-8 average is taken over all ten regions (decision 3). Nothing in
this chunk acts on the note: `k_sites` is set with 1.34e-8 (decision 9). The value is one argument
of the code (`persite_mu`), so it can be changed without touching anything else.

The user said later the same day that the note is about the U_T estimate across the whole genome,
not about this method. So nothing changes here, and the item stays with the user, for chunks 1 to 5.

#### Implementation (2026-12-08)

Written, tested and run on chromosomes 1-22; the result is in the next section.

What exists:

- `src/estimating_ud/blocks_sitesin_trinucmodel.py` (blocks, their place on the genome, the check
  against the filtered alignment) and `src/estimating_ud/by_chromosome/triplets_sitesin_trinucmodel.py`
  (`ud triplets-sitesin-trinucmodel --chrm <chr>`), with `scripts/slurm/by_chromosome/03d_triplets_sitesin_trinucmodel.sh`.
- `ud mutability --sites` and `ud uobs --sites` (`wholegenome` by default, or `sitesin_trinucmodel`).
  `by_chromosome/mutability.py` has no module-level label any more: `mutability.sites_of(name)` gives the
  label, the folder of the count tables and the list of regions, and every function takes it.
- `ud compare-sites` writes the comparison table of step 9. It was not a command in the plan; it is
  one because no table may be computed in a notebook.
- The notebook copies, run after the tables were written.
- Tests: `tests/triplet_coords/test_blocks_sitesin_trinucmodel.py`,
  `tests/by_chromosome/test_triplets_sitesin_trinucmodel.py` (a made-up chromosome whose filtered
  files are written by the real stages 1 and 3, compared with a count made base by base in another
  way), and additions to `tests/by_chromosome/test_summary_tables.py` and `tests/test_cli.py`.

Where the code differs from the text above, and what was found on the way:

- **Strand of a UTR position.** It is taken from the UTR stretches of
  `genic_coords.build_partition` before the repeats are removed, with
  `triplet_coords.stranded_blocks` deciding the strand position by position (decision 4). A block
  position that lies in no such stretch stops the stage. This is a weaker test than "the position
  lies in a block of chunk 1", which would also refuse a repeat; a repeat is masked in the fragments
  and so cannot be in a block.
- **A table from an earlier run.** The stage removes the table of its chromosome before it starts,
  so a run that stops leaves no table for `ud mutability` to read. A test found that it otherwise
  would.
- **The decision 19 genes.** Of the 8 genes, stage 1 aligned 6 (they have no stop codon; their
  coding sequence is incomplete in the annotation): ENSG00000172208, ENSG00000176922 and
  ENSG00000181273 on chromosome 11, ENSG00000175398 on 12, ENSG00000183024 on 17 and
  ENSG00000168828 on 9, about 5,600 block bases together. The other 2 (ENSG00000160818 on
  chromosome 1, ENSG00000196383 on 14) have a stop codon inside and were dropped by stage 1. So the
  cds length of this method is below the filtered cds length by 5,601 bases.
- **A check that tested nothing.** `mutability.mutation_rates` compared rates of about 1e-8 with
  `numpy.isclose` and its default absolute tolerance of 1e-8, under which any two such rates are
  equal. Both checks now use `rtol=1e-12, atol=0`. The committed tables pass (relative error about
  1e-16) and are unchanged.
- **The default is unchanged.** After the change, `ud mutability` and `ud uobs` with no `--sites`
  rewrite the eight `_UTwholegenome` tables with no difference from commit `d3e27a8`
  (`git diff --exit-code`), U_obs 6.324262586812371.

Chromosomes 21 and 22, run by hand in the session job (48 s and 81 s, 1.1 GB at the peak). In every
region the blocks are `trinucleotide_filtered.fa` exactly, in the three species:

| Region | chr 21 blocks | chr 21 bases | chr 22 blocks | chr 22 bases |
| --- | --- | --- | --- | --- |
| cds | 1,655 | 245,595 | 3,574 | 536,265 |
| utr5 | 501 | 20,838 | 1,059 | 42,180 |
| utr3 | 4,145 | 214,743 | 7,700 | 398,451 |
| introns | 105,027 | 5,574,099 | 122,897 | 6,271,968 |
| intronsAR | 65,443 | 4,250,094 | 99,353 | 6,063,825 |
| proximal5IG | 3,569 | 180,834 | 5,192 | 250,866 |
| proximal3IG | 3,103 | 156,231 | 4,650 | 217,731 |
| distalIG | 108,788 | 6,278,742 | 54,312 | 3,232,323 |

Blocks are short: 42 to 65 bases on average outside cds. Each block loses two trinucleotides
at its ends (they count in the length and take the mean mutability of the region), so about 4% of
the bases have no window of their own, against far fewer in U_T across the whole genome.

Positions held twice (step 4): intronsAR, 271,249 bases counted again on chromosome 21 (6.8% of the
distinct positions) and 300,926 on chromosome 22 (5.2%); cds, 246 bases on chromosome 22; no other
region. Written into `docs/todo.md`, "intronsAR counts the positions of overlapping genes more than
once".

#### Result (2026-12-08)

The array (job 25000224, chromosomes 1-22) finished in 1 to 13 minutes per chromosome with at most
3.8 GB. On every chromosome and in all eight regions the blocks are `trinucleotide_filtered.fa`
exactly, in the three species; no cds gene had to be refused. The six decision 19 genes were left
out of the counts: 5,601 bases, which is the whole difference between the length counted
(1,427,613,861) and the filtered length (1,427,619,462).

Lower bound (this method): **U_T = 38.26 and U_obs = 4.98** over 1.428 Gb, with a mean mutation
rate of 1.34e-8. Upper bound (U_T across the whole genome): U_T = 49.32 and U_obs = 6.32 over
1.836 Gb. From `results/tables/by_chromosome/using_sps_quality/UT_methods_comparison_sitesin_trinucmodel.csv` (`ud compare-sites`);
"upper" is U_T across the whole genome, "lower" is this method, mutation rates in units of 1e-8:

| Region | Sites, upper | Sites, lower | Ratio | Rate, upper | Rate, lower | Ratio | U_T, upper | U_T, lower | Ratio | U_obs, upper | U_obs, lower | Ratio |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| cds | 32,375,843 | 27,407,718 | 0.847 | 1.8745 | 1.8617 | 0.993 | 1.214 | 1.020 | 0.841 | 0.746 | 0.628 | 0.842 |
| introns | 609,265,871 | 485,197,563 | 0.796 | 1.3281 | 1.3171 | 0.992 | 16.183 | 12.781 | 0.790 | 2.782 | 2.198 | 0.790 |
| intronsAR | 541,176,838 | 422,880,066 | 0.781 | 1.3718 | 1.3857 | 1.010 | 14.848 | 11.719 | 0.789 | 1.249 | 0.989 | 0.792 |
| utr3 | 25,449,351 | 20,916,987 | 0.822 | 1.3668 | 1.3584 | 0.994 | 0.696 | 0.568 | 0.817 | 0.220 | 0.180 | 0.819 |
| utr5 | 3,150,405 | 2,316,702 | 0.735 | 2.7182 | 2.6152 | 0.962 | 0.171 | 0.121 | 0.708 | 0.095 | 0.067 | 0.708 |
| proximal5IG | 20,556,262 | 14,691,015 | 0.715 | 1.6600 | 1.6640 | 1.002 | 0.682 | 0.489 | 0.716 | 0.222 | 0.159 | 0.717 |
| proximal3IG | 17,185,205 | 12,267,753 | 0.714 | 1.3896 | 1.3790 | 0.992 | 0.478 | 0.338 | 0.708 | 0.085 | 0.060 | 0.710 |
| distalIG | 587,109,623 | 441,936,057 | 0.753 | 1.2815 | 1.2697 | 0.991 | 15.047 | 11.223 | 0.746 | 0.925 | 0.698 | 0.754 |
| **total** | 1,836,269,398 | 1,427,613,861 | 0.777 | 1.3429 | 1.3400 | 0.998 | 49.320 | 38.260 | 0.776 | 6.324 | 4.980 | 0.787 |

Why the two differ:

- **The length.** It is nearly the whole difference: the filtered alignments hold 77.7% of the
  annotated positions, from 71% (the two proximal intergenic classes) to 85% (cds). U_T falls by
  the same share, to 77.6%.
- **The constant.** `k_sites` = 2.5433e-8 against `k` = 2.5534e-8 (0.4% lower). Each is 1.34e-8
  divided by the mean relative mutability of what it is taken over: 0.5269 for the filtered
  positions of the eight regions, 0.5248 for all ten regions of the genome. The mean rate over the
  eight regions is therefore 1.34e-8 here and 1.3429e-8 in U_T across the whole genome (0.2% lower).
- **Which trinucleotides the filtered positions hold.** The mean relative mutability of a region
  changes by less than 1% in six regions. It is 3.4% lower in utr5 (1.028 against 1.065) and 1.4%
  higher in intronsAR (0.545 against 0.537). Together with the constant, the mutation rate of a
  region is between 3.8% lower (utr5) and 1.0% higher (intronsAR).
- **U_obs falls a little less than U_T** (to 78.7% against 77.6%), because the regions with the
  highest constraint kept more of their length: cds kept 85% and distalIG 75%. The share of U_obs in
  cds rises from 11.8% to 12.6%; the share in the genic non-coding regions is 69.0% (68.7%).

Other numbers of the run, chromosomes 1-22:

- Blocks: 23.7 million. Mean length 46 to 66 bases outside cds and 157 in cds. The two bases at the
  ends of each block have no window of their own: 3.0% to 4.4% of the bases outside cds, 1.3% in cds.
- Positions held twice: intronsAR counts 21,584,774 bases again (5.4% of its 401,295,292 distinct
  positions; 1.9% to 12.1% depending on the chromosome), cds 688 bases, the other six regions none.

Figures: `results/figures/by_chromosome/using_sps_quality/proportions_by_region_sitesin_trinucmodel.png` and
`mutrate_by_region_sitesin_trinucmodel.png`, from the two notebook copies.

Done when: `pytest` passes, both methods run, the comparison is written, and the documents say what
each one computes.

#### Counted on the gap-flank alignments (2026-12-17)

The constraint is fitted on the alignments of the gap flank since 2026-12-15, and holds
`intergenic_RNA` since 2026-12-16. This chunk follows since 2026-12-17 (user's go-ahead, after a
plan and an adversarial review). What is said above is the method of 2026-12-08; this is what
changed.

- **Which alignments** (point 1). For every region but cds, the filtered alignment of the gap
  flank, `trinucleotide_filtered_gapflank_<x>bpomitted.fa`, read with the stretches table stage 3
  writes beside it. The raw fragments of those regions are not opened. cds is unchanged.
- **What a block is** (point 2). For the non-cds regions a block is a stretch of that table: a run
  of consecutive kept columns. Stage 3 reads the trinucleotides from the first column of each
  slice (the columns more than the flank from every gap), not from the first column of the
  fragment.
- **The check** (step 3). For the non-cds regions: the stretches are the whole alignment, one
  after the other; the alignment has the length of its alnstat file; the Human bases of every
  stretch are the genome at its coordinates. The Chimpanzee and Orangutan rows are not compared
  here: stage 3 checks that the file is what it kept (`flank_filter.filter_block`). For cds the
  check is as before, in the three species.
- **Regions** (decision 17, extended by the user on 2026-12-17). Nine: the eight and
  `intergenic_RNA`, read on the plus strand as across the whole genome. `k_sites` is taken over
  the nine. intergenicAR is still not counted.
- **Positions held twice** (decision 13). Counted twice as before, but the gap-flank alignments of
  the non-cds regions hold none on chromosomes 1-22 (from the stretches tables): intronsAR is
  extracted from the merged gene spans since 2026-12-09. So the remark of decision 21 that they
  raise the lower bound is of the run of 2026-12-08.
- **The ends of a stretch** (decision 6B, confirmed by the user on 2026-12-17). The window stays
  inside the stretch, though each stretch now has coordinates and the neighbouring genome base
  could be read.
- **A stretch without coordinates** (user's decision, 2026-12-17) stops the chromosome. There is
  none in the trinucleotide tables of chromosomes 1-22.
- **Names** (decision 16). The gap-flank label follows `_sitesin_trinucmodel`:
  `human_triplets_sitesin_trinucmodel_gapflank_6bpomitted/`, the five U_T tables, the three U_obs
  tables and the comparison. The files without it are of 2026-12-08.
- **The earlier non-cds path** is removed (user's decision, 2026-12-17): the tables of 2026-12-08
  cannot be counted again.
- **The count table** has a column more, `aln_length`: the columns of the alignment the row was
  counted on. `ud mutability` refuses a table where it is not the alnstat length in the store.

State on 2026-12-17: chromosomes 21 and 22 counted and checked (`docs/todo.md`, "U_T and U_obs
under the gap-flank filter"); chromosomes 1-22, the U_T tables and U_obs not yet.

## What changed in the results

- **More positions.** U_T covers every annotated position of a region on chromosomes 1-22,
  including positions in no alignment block and positions not aligned in all three species: 1.836 Gb
  for the eight regions. The tables of the earlier method cover 1.895 Gb with X and 1.816 Gb without.
- **Constraint and U_T are measured on different positions.** The constraint comes from the filtered
  alignment (1.43 Gb for the eight regions on chromosomes 1-22) and is then applied to all positions of the region.
  This was already the case in the earlier method; U_T across the whole genome makes the difference
  larger.
- **Block ends.** With decision 6B the first and last base of each block get no trinucleotide; they
  still count in the length, and their mutability is taken to be the block's mean. For cds this
  means the bases at exon ends, whose true neighbours are intron bases, are not read at all.
- **Strand.** With decision 4B cds and UTR are read in the gene's direction, as cds was before; the
  other regions moved from a mix of strands to the plus strand. The few cds and UTR positions that
  genes of both strands share (strand 0) are read on the plus strand.
- **The U_obs rule and the constraint** (decision 7): U_obs is the sum of constraint times U_T per
  region and chromosome, with negative constraints at 0, on chromosomes 1-22, and the constraint is
  the one measured against the quality-aligned intergenicAR. The comparison in chunk 5 gives each of
  these effects on its own.
- **The region sizes** changed for `intronsAR` under decision 2A and for cds under decision 1A,
  because the genome annotation and the extracted data do not hold exactly the same positions.
