# Plan: count Human trinucleotides per block of each genomic region

Drafted on 2026-12-07 with an AI assistant and redone the same day around blocks (see "The idea").
Chunks 1, 2 and 3 are done (2026-12-07) and chunk 4 on 2026-12-08. Chunk 5 was revised and done
on 2026-12-08, after a review of the whole plan by a second AI agent. Chunk 6 is next.
Tick the boxes as the chunks are done, and record each decision in the section below when it is
taken.

## Why

U_T is computed from trinucleotide counts on `human_seq.fa` (notebook 03). That file is a pasted
sequence, so some of its trinucleotides do not exist in the genome:

- `ud human-seq` joins the Human sequence of every raw fragment end to end
  (`src/estimating_ud/stages/human_seq.py`, the `"".join(...)` line).
- Inside each fragment the masked stretches (`?`) are stripped (`humanseq.seq` in `apps.py`), so the
  bases on either side of every masked stretch become neighbours. This is the main source: on
  chromosome 21, `introns` has 23,621 uninterrupted stretches in 276 fragments.
- In cds the sequence is the spliced coding sequence, so a base at an exon end has the next exon as
  its neighbour, not the intron.
- The fragments carry the Human sequence on the strand of their alignment block, so the file mixes
  both strands (about 43% of the Human records of each non-cds class on chromosome 21 are minus).

Measured on chromosome 21, 0.1% to 2.1% of the triplets span a paste point, and pasting raises the
mean mutability of the non-cds classes by 0.15% to 0.4%. Two other things also happen today:
fragments with two Human records are silently skipped (64 of 284 for `distalIG` on chromosome 21),
and the sites counted are only those inside an alignment block.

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
no other species enters the counts. The raw alignment fragments appear in this plan in two places
only: chunk 2, which uses them to check that the annotation boundaries are the right ones, and the
second method of chunk 6.

A stretch of `N` (unknown bases, mostly centromeres) ends a block and belongs to no region; otherwise
6.6 Mb of `N` on chromosome 21 alone would be counted as distal intergenic length.

## How each region is defined

The right-hand column must reproduce what `eti alignments` extracted (`docs/pipeline_downloaddata.md`,
`scripts/download/`). In `eti`, the mask name `cds` is the canonical-transcript CDS of protein-coding
genes, `mrna` is the canonical-transcript exons of protein-coding genes, and every other name in the
list files is a `repeat_type` of the install's repeat tables.

| Region | Extracted for the constraint as | Blocks on the genome |
| --- | --- | --- |
| cds | canonical CDS of one-to-one orthologs (`eti homologs`) | `cds` intervals of `genic_coords.build_partition` (decision 1) |
| utr5, utr3 | `genic_coordinates/chrom<chr>_utr5.tsv`, `_utr3.tsv`; repeats of `allAR_1column.txt` masked | the same tables minus those repeats |
| introns | `chrom<chr>_genes_merged.tsv`; `mrna`, `cds` and the repeats of `exons_allAR_1column.txt` masked | `introns` intervals of the partition minus those repeats |
| intronsAR | each protein-coding gene span; everything except the repeats of `focalAR_1column.txt` masked | focal repeats inside genes (decision 2) |
| proximal5IG, proximal3IG, distalIG | the three tables in `intergenic_coordinates/`; repeats of `allAR_1column.txt` masked | the same tables minus those repeats |
| intergenicAR | `chrom<chr>_intergenic.tsv`; everything except focal repeats masked | that table intersected with the focal repeats |
| other | not extracted | every position in none of the regions above (decision 3) |

Where `Dust` is used (checked against the list files on disk, 2026-12-07; an earlier version of this
plan said the UTR and intergenic list had no `Dust`, which was wrong):

- `allAR_1column.txt` and `exons_allAR_1column.txt` hold the same twelve repeat types, `Dust`
  included; the second only adds `mrna` and `cds`. So `Dust` is removed from utr5, utr3, introns,
  proximal5IG, proximal3IG and distalIG.
- `focalAR_1column.txt` holds LINE, SINE, Type II Transposons and LTRs only. `Dust` does not define
  intronsAR or intergenicAR; a `Dust` stretch inside a focal repeat stays in them as part of that
  repeat.
- cds is extracted without a repeat list, so `Dust` inside cds stays cds.
- Every other `Dust` position (in a UTR, an intron or intergenic sequence, outside a focal repeat)
  falls in `other`.

Keep each region on its own list file, so the blocks follow the files if a list changes.

Two of these have never been used by the pipeline and are assumptions until chunk 2 checks them: the
`introns` and `cds` intervals of `build_partition` are computed but not written to any table. The
`intronsAR` extraction used no coordinate table at all (`--coord_names`).

## Decisions to take before coding

Record the choice and the date under each one.

1. **cds gene set.** Blocks chunk 1.
   - A (recommended): the canonical CDS of every protein-coding gene, as in `genic_coords`.
   - B: only the genes with a file in `cds/alldata_chrm<chr>`, the set the constraint was fitted on.
   - Decision: **A, taken 2026-12-07.** All protein-coding genes.
2. **intronsAR.** The extraction did not remove exons and handled overlapping genes separately, so
   some positions were extracted twice. Blocks chunk 1.
   - A (recommended): focal repeats inside the `introns` intervals only. Each position is counted
     once and no exon sequence enters.
   - B: focal repeats anywhere in the merged gene spans, closer to what was extracted.
   - Decision: **A, taken 2026-12-07.** Only focal repeats in introns.
3. **What the 1.34e-8 average is taken over.** Notebook 04 averages over the eight regions that
   enter U_d. Blocks chunk 5; chunk 1 produces the `intergenicAR` and `other` blocks either way.
   - A (recommended): average over every counted position of chromosomes 1-22 and X, including
     `intergenicAR` and `other`.
   - B: keep averaging over the eight regions.
   - Decision: **A without chromosome X, taken 2026-12-08.** The 1.34e-8 average is taken over every
     counted position of chromosomes 1-22: all ten regions, `intergenicAR` and `other` included.
     The positions of chromosome X do not enter the average.
     **Chromosome X is also left out of U_T across the whole genome (user, 2026-12-08):** this
     method reads the tables of chromosomes 1-22 only, so its mutation rates, region lengths, U_T
     and the U_d built on them hold no X position. `chrmX.csv` stays on disk and is not read. The
     constraint that U_T is multiplied by is also read for chromosomes 1-22 only (chunk 5), so the
     U_obs built on it holds no X at all. The estimates of the earlier method still include X:
     the open item in `docs/todo.md` ("Remove chromosome X from the estimates").
4. **Strand.** The Oman model is not strand-symmetric (the rates of ACG and CGT differ by about 1%).
   Today cds is counted on the coding strand and every other region on a mix of both strands.
   Blocks chunk 3.
   - A (recommended): plus strand everywhere.
   - B: reverse-complement cds and UTR blocks of minus-strand genes.
   - Decision: **B, taken 2026-12-07.** cds, utr5 and utr3 blocks of minus-strand genes are read in the
     gene's direction (reverse-complemented); every other region is read on the plus strand.
     Consequence for chunk 1: every cds and UTR block must carry the strand of its gene.
     Blocks where genes on both strands overlap have no single direction (strand 0;
     `genic_coords.strand_of` already returns 0 for them). **Rule, taken 2026-12-07 once the size of
     the overlap was known (0.0106% of the genome, 1.15% of utr3):** a strand-0 block is read on the
     strand the Human genome sequence is recorded on, the plus strand, and its trinucleotides are
     counted like those of any other block. It is one block, so each of its positions is counted
     once, not once per gene. This replaces the first rule of the same day (keep the length,
     contribute no windows).
5. **Output file.** Blocks chunk 4.
   - Proposed: one file per chromosome, `$DATA/human_triplets/chrm<chr>.csv`, one row per region with
     the columns `Region, Chromosome, n_blocks, length, n_triplets` followed by the 64 trinucleotides.
   - Decision: **as proposed, taken 2026-12-07.** `n_triplets` is the number of windows counted, which
     with decision 6B is the length minus two per block.
6. **The two ends of a block.** A window of three bases that stays inside a block of length L gives
   L - 2 trinucleotides: the first and the last base of the block are never the middle of a window.
   Repeats cut the regions into many short blocks (on chromosome 21 the typical uninterrupted stretch
   is 150 to 270 bases, 58 for `utr5`), so this leaves roughly 1% of the bases of most regions
   without a trinucleotide, and about 3% for `utr5`. Blocks chunk 3.
   - A (recommended): let the window read one base beyond each end of the block. The neighbour is a
     real base of the genome that belongs to another region. A block of length L then gives L
     trinucleotides, one per base, and nothing is lost.
   - B: keep the window strictly inside the block (L - 2 trinucleotides). The length of the block is
     still L, so U_T is computed as the mean mutability of the counted windows times the full length.
   - Decision: **B, taken 2026-12-07.** The window stays inside the block. Each block contributes
     L - 2 trinucleotides (none if L < 3) and its full length L.

## Chunks

Each chunk can be reviewed on its own. Chunks 1 to 3 change no existing behaviour.

### Chunk 1: split one chromosome into blocks per region

New module `src/estimating_ud/triplet_coords.py`. It works with positions only; no sequence is read.

- [x] Read the repeat positions of one chromosome for a list file (`allAR_1column.txt`,
      `exons_allAR_1column.txt`, `focalAR_1column.txt`), through the annotation query `eti` itself
      uses, so the coordinate convention is the one used when the alignments were masked.
- [x] Build the genic regions from `genic_coords.build_partition` and the intergenic regions from
      `intergenic_coords.build_intergenic`, then apply the repeat rule of each region from the table
      above with `merge`, `subtract` and `intersect` from `genic_coords.py`.
- [x] Build `other` as the chromosome minus every region.
- [x] Return, for each region, its blocks as a sorted list of `[start, stop)` pairs. Touching pieces
      of the same region are merged into one block, except that cds and UTR pieces of genes on
      different strands stay separate blocks (decision 4).
- [x] Give every cds, utr5 and utr3 block the strand of its gene: 1, -1, or 0 where genes on both
      strands overlap.
- [x] Estimate the size of the strand-0 overlap for chromosomes 1-22 and X: the number of blocks and
      bases with strand 0 in each of cds, utr5 and utr3, as a share of that region and as a share of
      the Human genome (chromosomes 1-22 and X, without `N`).
- [x] Refuse to return the blocks if any two regions share a position (`genic_coords.overlaps_between`).
- [x] Tests on a synthetic annotation: a gene on each strand, overlapping genes, a repeat that
      crosses a region boundary, a repeat type that is in one list and not in another.

Done when: the tests pass, and for chromosome 22 the block lengths of all regions add up to the
chromosome length.

**Done 2026-12-07.** `tests/triplet_coords/` passes (30 tests; the whole suite, 138 tests, passes).
For chromosome 22 the regions add up to 50,818,468, the chromosome length, and the same holds for
each of chromosomes 1-22 and X (`python -m estimating_ud.triplet_coords` prints the sizes; about
three minutes and 4.3 GB for all 23). The sizes still include `N`, which chunk 3 cuts out.

Strand-0 overlap, chromosomes 1-22 and X (genome without `N`: 2,911,224,070 bases):

| Region | Strand-0 blocks | Strand-0 bases | Share of the region | Share of the genome |
| --- | --- | --- | --- | --- |
| cds | 19 | 1,429 | 0.0042% of 33,679,960 | 0.00005% |
| utr5 | 33 | 3,007 | 0.091% of 3,320,654 | 0.0001% |
| utr3 | 1,100 | 303,973 | 1.15% of 26,473,826 | 0.0104% |
| total | 1,152 | 308,409 | 0.49% of the three together | 0.0106% |

Strand 0 is decided position by position: a stretch is cut where the strand changes, so only the
positions that genes of both strands give to the same region get 0 (`genic_coords.strand_of` gives 0
to a whole merged interval instead).

> **Stop here and report to the user (note of 2026-12-07).** Before moving on to chunk 2, give the user
> the estimate of what proportion of the Human genome has the strand-0 overlap (genes on both strands
> overlapping in cds or UTR), per region and in total. The user decides whether the rule of decision 4
> stands once the size is known. Do not start chunk 2 until the user says so.
>
> Answered 2026-12-07: the user started chunk 2 and then changed the rule (see decision 4): strand-0
> blocks are read on the plus strand and counted.

### Chunk 2: check the blocks against the constraint data

A check script, not part of the package. Raw fragment names carry Human coordinates
(`homo_sapiens:21:<start>-<end>:<strand>`, 0-based, minus-strand records reverse-complemented), so
the unmasked Human bases of each fragment can be placed on the genome.

- [x] For chromosomes 21 and 22 and every region, list the unmasked Human bases of the raw fragments
      that fall outside the chunk 1 blocks of that region.
- [x] Report, per region, the share of the chunk 1 blocks that no fragment covers. This is sequence
      the genome count gains over `human_seq.fa`.
- [x] cds needs its own check, because its raw files are named by gene (`homo_sapiens-ENSG...`) and
      carry no positions. For each gene with a file in `cds/alldata_chrm<chr>`, cut its coding pieces
      out of the genome, join them in the gene's direction, and confirm the result equals the Human
      sequence of that file.
- [x] Report how many cds genes and bases are in the chunk 1 blocks but have no file in
      `cds/alldata_chrm<chr>` (decision 1 counts all protein-coding genes; the constraint used only
      genes with a one-to-one ortholog), so the size of that gap is known.

Done when: the first list is empty, or every entry is explained, and the cds sequences match. Do not
start chunk 3 before this is settled: it is the evidence that the regions are the ones the constraint
used.

**Done 2026-12-07** with `scripts/check_blocks_against_fragments.py` (chromosomes 21 and 22, under a
minute; `--list <file>` writes the stretches outside the blocks, one per row, with the reason).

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

**Decision, taken 2026-12-07:** U_T across the whole genome keeps counting `intronsAR` and
`intergenicAR` on the blocks as defined in chunk 1 (focal repeats only). The extra sequence in the extracted fragments is
not added to the blocks.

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

One function: given the chromosome sequence and one block, return the block's trinucleotide table and
its length.

- [x] Load one Human chromosome from `install/genomes/homo_sapiens/genome-seqs.c3h5u` with the `eti`
      genome loader (`ensembl_tui._genome.load_genome`, then `genome.seqs["<chr>"]`). Tried on
      chromosome 21 on 2026-12-07: 46.7 Mb read in under a second, upper-case A, C, G, T and N only,
      plus strand, coordinates matching the raw fragment names (169 Human records of `utr5` and
      `distalIG` compared, none differing).
- [x] Cut every block at stretches of `N`, so a block holds only A, C, G and T.
- [x] For a cds, utr5 or utr3 block of a minus-strand gene, reverse-complement the block's letters
      before counting (decision 4). Every other block is counted as stored.
- [x] A strand-0 block (genes on both strands overlap) is counted as stored, on the plus strand
      (decision 4). Test: its trinucleotides are those of the plus strand, and it is counted once.
- [x] Slide the window of three bases along the block one base at a time, staying inside the block,
      and count each trinucleotide (decision 6): L - 2 trinucleotides for a block of length L.
- [x] Return the table (up to 64 trinucleotides) and the length of the block.
- [x] Tests on short made-up sequences with the counts worked out by hand: a block of length 1, 2 and
      3, a block next to an `N`, a block at each end of the chromosome, two blocks of different
      regions side by side, a minus-strand cds block, and a minus-strand intron block (not reversed).

Done when: the tests pass.

**Done 2026-12-07** in `src/estimating_ud/triplet_counts.py` (`split_at_unknown`, `count_block`), with
`tests/triplet_coords/test_triplet_counts.py` (11 tests; 41 in the folder pass).

- The chromosome is read from the same store, `genome-seqs.c3h5u`, directly with `cogent3_h5seqs`
  (`open_sequences`), not through `load_genome`: the `load_genome` object was not needed, and chunk 2
  compared 69.3 million bases read this way with the raw fragments.
- Only upper-case A, C, G and T count as bases. Anything else cuts a block.
- A strand-0 block is counted on the plus strand and is one block. A strand-0 block that touches a
  block of strand 1 or -1 stays a separate block, so the two windows across each such boundary are
  not counted (as at any other block end).
- Tried on chromosome 22 (2.6 seconds for all blocks, so chunk 4 needs no faster path): every A, C,
  G and T of the chromosome is in exactly one block (39,159,777 bases), no `N` is in a block, and the
  strand-0 blocks hold the 246 cds, 15 utr5 and 4,213 utr3 bases found in chunk 1, each counted once.

### Chunk 4: add up by region and chromosome, and make it a pipeline step

- [x] For one chromosome, apply chunk 3 to every block of chunk 1, then add the tables and the
      lengths of all blocks of the same region. Keep the number of blocks per region as well.
- [x] If counting block by block is too slow on chromosome 1, compute all blocks at once, with a test
      showing the result is identical to the block-by-block sum.
- [x] New stage `src/estimating_ud/stages/human_triplets.py` with `run(chrm, data_root)`, new command
      `ud human-triplets --chrm <chr>` in `cli.py`, and a path helper in `regions.py`.
- [x] Write `$DATA/human_triplets/chrm<chr>.csv` (decision 5): one row per region, columns `Region,
      Chromosome, n_blocks, length, n_triplets` and the 64 trinucleotides.
- [x] New wrapper `scripts/slurm/03c_human_triplets.sh`, `--array=1-23` (Y is not used downstream).
      `03b_human_seq.sh` stays for the second method (chunk 6).
- [x] Run chromosome 22 by hand, then submit the array.

Done when: all 23 chromosomes have a table, the logs are clean, and for every chromosome the lengths
of all regions add up to the chromosome length minus its `N` bases.

**Done 2026-12-08.** Code and array job on 2026-12-07, results checked the next day.

- `triplet_counts.count_chromosome`, `stages/human_triplets.py`, `ud human-triplets`,
  `regions.human_triplets_csv`, `scripts/slurm/03c_human_triplets.sh` and
  `tests/triplet_coords/test_human_triplets.py` are written; the tests of the folder and
  `tests/test_cli.py` pass. The whole suite was rerun on 2026-12-08 (below).
- No faster path was needed: counting all blocks of chromosome 22 takes 2.6 seconds.
- `n_blocks` counts the blocks after they are cut at `N`. The stage refuses to write a table unless
  the region lengths add up to the number of A, C, G and T of the chromosome.
- Chromosome 22 by hand: 15 seconds, 3.5 GB; the lengths add up to 39,159,777, the chromosome length
  (50,818,468) minus its `N` (11,658,691).
- A loop over the 23 chromosomes inside the interactive session's job (8 GB, mostly in use) was
  stopped: chromosome 1 was killed for memory. It wrote the tables of chromosomes 2, 3 and 4 through
  the wrapper; its logs are `logs/human_triplets_byhand_*`.
- Array submitted with the user's approval: **job 24991939**, tasks 1-23, 1 task and 10 GB each.

Checked 2026-12-08:

- [x] `sacct -j 24991939` shows 23 COMPLETED tasks with exit code 0, and the 23
      `logs/human_triplets_24991939_*.err` are empty. The largest task used 2.8 GB and took 38 seconds.
- [x] `$DATA/human_triplets/` holds `chrm1.csv` ... `chrm22.csv` and `chrmX.csv`. Each has the 10
      regions in order and 69 columns, its 64 counts add up to `n_triplets`, and its `length` column
      adds up to the chromosome length minus its `N`. Over the 23 chromosomes: 2,911,224,070 bases,
      the genome without `N` of chunk 1, and 2,890,589,355 trinucleotides.
- [x] The whole test suite passes (156 tests).

The array rewrote the tables of chromosomes 2, 3, 4 and 22 that the runs by hand had written. The
logs of those runs, `logs/human_triplets_byhand_*`, are still in `logs/` (not tracked by git).

### Chunk 5: notebooks and tables

> **Revised on 2026-12-08 at the user's request and done the same day** (results at the end of the
> chunk).

Decisions that shape this chunk, all taken by the user on 2026-12-08:

- **Decision 3** (above): the 1.34e-8 average is taken over every counted position of chromosomes
  1-22, and chromosome X is left out of U_T across the whole genome altogether.
- **Output names:** every table and figure of this method carries the label `_UTwholegenome`
  before the extension, so nothing written today is overwritten. The label was `_genome` at first
  and the method was called the genome method; the user renamed both on 2026-12-08, after the
  chunk was done, to `_UTwholegenome` and "U_T across the whole genome".
- **Notebooks 03 to 05 are changed in place** to read the chunk 4 tables. The code that computes
  from `human_seq.fa` leaves them; it stays in git history for the second method of chunk 6.
- **U_obs is computed per region and chromosome first.** Until now notebook 05 multiplied the mean
  constraint of a region (averaged over chromosomes) by the U_T of the region (summed over
  chromosomes). Now the constraint of a region on a chromosome is multiplied by the U_T of the same
  region on the same chromosome, and the U_obs estimate is the sum of all these products.
- **A negative constraint is set to 0**, so the U_obs of that region on that chromosome is 0. Until
  now the clipping was done on the region total only, where it never applied.
- **Constraint of chromosomes 1-22 only.** The X rows of the constraint table are not read.
- **The constraint comes from the quality-aligned pipeline**, not from `ud constraint`: the table
  `trinuc_constraint_qualityneutral_window60_qualitythreshold0.5.csv`, which
  `scripts/uobs_quality_aligned.py` writes. Its neutral reference is the intergenicAR alignment
  filtered by sp_score (window 60, threshold 0.5). Per region its constraint is 0.006 to 0.016
  lower than the one of `trinuc_constraint.csv`.
- **What the two figures show:**
  - `proportions_by_region`: for the sequence length, U_T and U_obs, the bar of a region is its sum
    over chromosomes divided by the total over the eight regions that have a constraint. The
    constraint bar is the mean over chromosomes 1-22 of the constraint with the negative values at
    0, the same values that enter U_obs.
  - `mutrate_by_region`: the bar of a region is the average over chromosomes of U_T divided by
    twice the length. This is mu, the mutation rate per site of a haploid genome, as in the figure
    of today. The average is the plain mean of the 22 chromosome values, not weighted by length
    (confirmed by the user; the length-weighted mean is 0.4% to 1.8% lower per region).

In symbols, for region r and chromosome c (1 to 22), with k the constant of decision 3:

    mu[r,c]         = k * mean_mutability[r,c]
    U_T[r,c]        = 2 * mu[r,c] * length[r,c]            (decision 6B: the length, not the windows)
    constraint[r,c] = max(0, value in the quality-aligned constraint table)
    U_obs[r,c]      = constraint[r,c] * U_T[r,c]
    U_obs           = sum over r and c of U_obs[r,c]

    share of length[r] = sum over c of length[r,c] / sum over r and c of length[r,c]
    share of U_T[r]    = sum over c of U_T[r,c]    / sum over r and c of U_T[r,c]
    share of U_obs[r]  = sum over c of U_obs[r,c]  / U_obs
    constraint bar[r]  = mean over c of constraint[r,c]
    mutrate bar[r]     = mean over c of U_T[r,c] / (2 * length[r,c])     (equal to mu[r,c])

The sums over r run over the eight regions that have a constraint (`cds`, `utr5`, `utr3`, `introns`,
`intronsAR`, `proximal5IG`, `proximal3IG`, `distalIG`). `intergenicAR` and `other` enter the constant
k only.

What the constraint table holds today (checked 2026-12-08, nothing written): 184 rows, eight regions
by chromosomes 1-22 and X, so 176 rows are used. Two of them are negative, both `intronsAR`:
chromosome 8 (-0.034) and chromosome 16 (-0.018). The table exists; chunk 5 does not re-run the
script that wrote it. With the negative values at 0 the mean constraint of `intronsAR` is 0.0789,
where the mean of the values as read is 0.0766; no other region changes.

- [x] `03_estimating_mutrates.ipynb`: read the chunk 4 tables of chromosomes 1-22 (no X), all ten
      regions. `sitesTimesMutability` is the sum of count times mutability, `mean_mutability` is that
      sum divided by the number of trinucleotides counted, and `numb_sites` is the length. Write
      `mutability_motiflength3_UTwholegenome.csv`.
- [x] `04_summarystats_mutability.ipynb`: the normalising constant k from the mean mutability
      weighted by length over all ten regions of chromosomes 1-22. Then, for the eight regions:
      - the mutation rate and the U_T of every region and chromosome, written to a new table
        `UT_perregion_perchromosome_motiflength3_UTwholegenome.csv`
        (`Region, Chromosome, mean_mutation_rate, numb_sites, UT`). `mean_mutation_rate` is
        mu[r,c], which is U_T[r,c] / (2 * length[r,c]);
      - per region: the sum of U_T over chromosomes and its share
        (`UT_perregion_motiflength3_UTwholegenome.csv`), the sum of the length and its share
        (`length_perregion_UTwholegenome.csv`), and the mean and SEM over chromosomes of the mutation
        rate (`average_mutrates_motiflength3_mean_sem_UTwholegenome.csv`).
- [x] `05_Ud_estimation.ipynb`:
      - read the quality-aligned constraint table and the per-chromosome U_T table, keep chromosomes
        1-22, set the negative constraints to 0 and compute U_obs[r,c];
      - write `Uobs_perregion_perchromosome_UTwholegenome.csv` (`Region, Chromosome, Constraint` as read,
        `Constraint_used` with the negatives at 0, `UT, Uobs`) and `Uobs_perregion_UTwholegenome.csv` (per
        region: mean of `Constraint_used`, length and share, U_T and share, mean mutation rate,
        U_obs and share);
      - total U_obs = the sum of U_obs[r,c];
      - `proportions_by_region_UTwholegenome.png`: per region, the constraint bar and the three shares
        defined above;
      - `mutrate_by_region_UTwholegenome.png`: per region, the mean over chromosomes of
        U_T / (2 * length), with the axis label mu as today;
      - check the line that divides the number of sites by 3.2e9 against the new coverage.
- [x] `scripts/uobs_quality_aligned.py` is not changed in this chunk. Notebook 05 reads the
      constraint table it writes, so the order becomes `ud quality fit-spscore`, then the script,
      then notebook 05, and notebook 05 no longer reads `trinuc_constraint_mean_sem.csv` of notebook
      02. The script's own U_obs step keeps the old rule and reads the old tables of notebook 04
      (`length_perregion.csv`, `UT_perregion_motiflength3.csv`), which stay on disk but are no
      longer rewritten by the changed notebook 04. What happens to that step is decided with the
      second method in chunk 6.
- [x] Compare the new U_T, lengths and U_obs with the earlier values and write down the reason for
      each change. Give the steps in between, so each effect is seen on its own:
      1. the values of 2026-11-30: `trinuc_constraint.csv`, old rule (mean constraint times summed
         U_T), `human_seq.fa` tables, with X: U_T 50.79, 1.895 Gb, U_d 7.17;
      2. the same with the quality-aligned constraint: U_d 6.44
         (`Uobs_qualityneutral_window60_qualitythreshold0.5.csv`);
      3. step 2 without chromosome X, the constant k computed again without X;
      4. step 3 under the per-chromosome rule, with the negative constraints at 0;
      5. U_T across the whole genome.

Done when: the tables in `results/tables/` are written and the differences are explained.

**Done 2026-12-08.** Notebooks 03, 04 and 05 were changed in place and run in order with the `udenv`
kernel; each ran without error. Nothing written before was overwritten: the seven new tables and the
two new figures all carry `_UTwholegenome`.

Points raised by the review and built into the notebooks:

- U_T is `2 * mean_mutation_rate * numb_sites`, with the length. The earlier line of notebook 04,
  `2 * k * sitesTimesMutability`, would have used the number of trinucleotides counted, which is
  0.7% below the length for the eight regions and 2.0% below for `utr5`.
  `mutability_motiflength3_UTwholegenome.csv` has one more column than planned, `numb_motifs`, the number of
  trinucleotides counted, so `sitesTimesMutability` can be read correctly.
- The `Chromosome` column is read as text in notebook 05 for both tables (the constraint table holds
  `X`, the genome tables do not, and the two would otherwise not match).
- Checks that stop the notebooks if they fail: the 64 trinucleotides of the count tables are those
  of the Oman model; notebook 05 joins exactly 176 rows (8 regions by 22 chromosomes); the three
  shares each sum to 1; the mean rate over all ten regions is 1.34e-8 and their U_T is
  2 x 1.34e-8 x the total length; the sum of U_obs per region equals the sum per chromosome.
- The 3.2e9 line of notebook 05 is kept and a second value added: the eight regions are 57.4% of
  3.2e9 and 66.6% of the counted positions of chromosomes 1-22 (2,756,331,041, all ten regions).

Result, chromosomes 1-22 (`Uobs_perregion_UTwholegenome.csv`; the two `intronsAR` values set to 0 are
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

The mean constraint and the mean mu are plain means over chromosomes, so in this table the mean
constraint times U_T is not U_obs, and twice the mean mu times the length is not U_T.

The comparison, step by step. Steps 1 to 4 were computed from the tables already on disk
(`mutability_motiflength3.csv` per region and chromosome, and the two constraint tables), not by a
notebook; step 5 was recomputed from the chunk 4 tables apart from the notebooks, with the same
result.

| Step | Sites (Gb) | U_T | U_obs |
| --- | --- | --- | --- |
| 1. 2026-11-30: `trinuc_constraint.csv`, old rule, `human_seq.fa` tables, with X | 1.895 | 50.79 | 7.17 |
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
- **4b to 5a, +0.09:** U_T across the whole genome itself. Seven regions gain 2.0% to 6.3% of length (positions
  in no alignment block, fragments with several Human records, and for cds the genes without a
  one-to-one ortholog), which adds 0.17 to U_obs. `intronsAR` loses 5.2% of its length (decision 2A,
  positions extracted twice, and the records `--mask_shadow` left unmasked), which takes 0.08 away.
  The mutation rate per site of a region moves by -0.7% to +0.5% (no pasting, strand, block ends,
  other positions).
- **5a to 5b, +0.01 (0.22%):** the eight regions are slightly more mutable than `intergenicAR` and
  `other`, so normalising over all ten regions raises their rates by 0.22%.

For reference, U_T across the whole genome with the constraint of `trinuc_constraint.csv`
(chromosomes 1-22, same rule) gives a U_obs of 7.00.

Left as it was, for chunk 6: `CLAUDE.md` and the other documents still describe the earlier notebook
chain, and nothing rewrites the earlier tables of notebooks 03 and 04 any more.

### Chunk 6: a second method for U_T, and the documents

The old path is not removed. There will be two methods to infer U_T:

- **U_T across the whole genome** (chunks 1 to 5): counts on the blocks of the Human genome.
- **Second method**: computes something similar to what is used today, that is, U_T from the Human
  sequence of the alignment fragments the constraint was estimated on. Its exact definition is still
  to be written down.

Only after chunk 5 has been compared.

- [ ] Define the second method: which sequence it counts on, and whether it keeps the pasting of
      `human_seq.fa` as it is or handles the paste points differently.
- [ ] Keep what the second method needs: `stages/human_seq.py`, `gethumanseq_cds_unaligned`,
      `gethumanseq_noncds_aligned`, `number_of_motifs`, `human_seq_fasta`, the `human-seq` command,
      `03b_human_seq.sh` and their tests. Nothing is removed until the definition says it can go.
- [ ] Give the two methods separate output names, so neither overwrites the other.
- [ ] Say in the documents which method feeds the reported U_d.
- [ ] Update `CLAUDE.md`, `README.md`, `docs/pipeline_constraint_estimates.md`,
      `docs/pipeline_summary.md` and the diagram text so they describe both methods.
- [ ] `docs/todo.md`: revise "Two different definitions of number of sites". For U_T across the
      whole genome the gap it describes remains and gets wider (see below). Revise "Remove
      chromosome X from the estimates" as well: the U_obs built on U_T across the whole genome now
      holds no X.
- [x] Decide what `scripts/uobs_quality_aligned.py` does with its own U_obs step. Decided
      2026-12-08: the script is removed. Its constraint tables are written by
      `ud constraint --neutral quality` (byte for byte the same, job 24997327) and its U_obs step
      is dropped; U_obs is `ud uobs`. The calculations of notebooks 03, 04 and 05 moved to
      `ud mutability` and `ud uobs` on the same day, with the same tables, and the notebooks only
      plot. The earlier tables (`length_perregion.csv`, `UT_perregion_motiflength3.csv`,
      `mutability_motiflength3.csv`, `average_mutrates_motiflength3_mean_sem.csv`,
      `Uobs_qualityneutral_window60_qualitythreshold0.5.csv`) are on disk and in git, written by
      nothing.

Done when: `pytest` passes, both methods run, and the documents say what each one computes.

## What will change in the results

- **More positions.** U_T will cover every annotated position of a region on chromosomes 1-22,
  including positions in no alignment block and positions not aligned in all three species. The
  tables of the earlier method cover 1.895 Gb with X and 1.816 Gb without.
- **Constraint and U_T are measured on different positions.** The constraint comes from the filtered
  alignment (about 1.48 Gb for the eight regions) and is then applied to all positions of the region.
  This is already the case today; U_T across the whole genome makes the difference larger.
- **Block ends.** With decision 6B the first and last base of each block get no trinucleotide; they
  still count in the length, and their mutability is taken to be the block's mean. For cds this
  means the bases at exon ends, whose true neighbours are intron bases, are not read at all.
- **Strand.** With decision 4B cds and UTR are read in the gene's direction, as cds is today; the
  other regions move from today's mix of strands to the plus strand. The few cds and UTR positions
  that genes of both strands share (strand 0) are read on the plus strand.
- **The U_obs rule and the constraint change** (chunk 5): U_obs is the sum of constraint times U_T
  per region and chromosome, with negative constraints at 0, on chromosomes 1-22, and the constraint
  is the one of the quality-aligned pipeline. Chunk 5 reports each of these effects on its own.
- **The region sizes change** for `intronsAR` under decision 2A and for cds under decision 1A, because
  the genome annotation and the extracted data do not hold exactly the same positions.
