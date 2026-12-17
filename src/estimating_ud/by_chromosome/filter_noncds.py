"""Stage 3: gap-flank and degenerate filtering of every pre-aligned (non-cds) region.

This includes ``utr5``, ``utr3`` and ``introns``: they are extracted by coordinates with the exons
and repeats they must not contain already masked, so they need no sampling step of their own.

Every raw fragment is one block of alignment. It is renamed, passed through
:func:`estimating_ud.flank_filter.filter_block` (nothing is kept within ``flank`` columns of a gap;
what is left is filtered with ``omit_degenerates``), and the filtered blocks are concatenated in the
order of the data store. Three files are written per region, all with the label of the flank
(:func:`estimating_ud.regions.gapflank_label`):

    <label>_gapflank_<x>bpomitted.fa              the filtered alignment
    <label>_alnstat_gapflank_<x>bpomitted.txt     its length
    <label>_stretches_gapflank_<x>bpomitted.csv   where its columns lie on the genome

The stretches table has one row per run of consecutive kept columns of a fragment, in the order of
the alignment:

    fragment, strand, genome_start, genome_stop, aln_start, aln_stop

``aln_start`` and ``aln_stop`` are the columns of the stretch in the filtered alignment (0-based,
stop not included). ``genome_start`` and ``genome_stop`` are its Human bases on the plus strand,
numbered as in the name of the Human record (``homo_sapiens:<chr>:<start>-<stop>:<strand>``), and
``strand`` is the strand that record is written on: a stretch of strand -1 is the reverse complement
of the genome. The three are empty when the Human record cannot be placed (a name of another form,
or a length that is not the one of its name); the fragment is filtered all the same.
``ud triplets-sitesin-trinucmodel`` reads the table of the trinucleotide alignment: it counts the
Human trinucleotides of the stretches (U_T on the sites in the trinucleotide model) and refuses a
table that holds a stretch without coordinates.

A fragment the renaming step gives nothing for is skipped: nothing of it is in the alignment or in
the table. That is a fragment that does not hold exactly one record of each of the three species.
``eti`` writes several records of a species where the alignment block holds a duplicated segment
(docs/todo.md), and none where the species is not in the block. :func:`run` reports how many
fragments were skipped for each reason and the unmasked Human bases they hold
(:data:`SKIPPED_REASONS`). The report counts what the renaming step leaves out; it does not decide it.
"""

from __future__ import annotations

import csv
from pathlib import Path
from typing import Callable

import numpy
from cogent3 import get_app

from estimating_ud import apps
from estimating_ud.blocks_sitesin_trinucmodel import (
    HUMAN,
    NONCDS_SEPARATOR,
    SPECIES,
    STRETCH_COLUMNS,  # written here, read by ud triplets-sitesin-trinucmodel
    BlocksError,
    genome_interval,
    parse_record_name,
)
from estimating_ud.flank_filter import filter_block
from estimating_ud.regions import (
    GAP_FLANK,
    MOTIF_LENGTH,
    NONCDS_REGIONS,
    alnstat_path,
    check_coordinate_named,
    check_flank,
    check_submodel,
    filtered_fasta,
    raw_dir,
    stretches_csv,
    write_alnstat,
)
from estimating_ud.by_chromosome._common import open_fasta_store

HUMAN_NAME = "Human"
# why a fragment is skipped, and how the report says it. A fragment where one species has no record
# and another has several counts as "no record": it holds no alignment of the three, whatever is
# done with its duplicates. "several records" is then only the fragments that hold all three species.
SEVERAL_RECORDS, NO_RECORD, NOT_RENAMED = "several_records", "no_record", "not_renamed"
SKIPPED_REASONS = {
    SEVERAL_RECORDS: "every species has a record in them and one has more than one",
    NO_RECORD: "a species has no record in them",
    NOT_RENAMED: "their records could not be renamed, though each species has one",
}


def human_record(aln):
    """Where the Human record of a raw fragment lies, or None if its name or its length does not say.

    ``aln`` is the fragment as loaded, with the names ``eti`` gave its records.
    """
    names = [name for name in aln.names if name.split(NONCDS_SEPARATOR)[0] == HUMAN]
    if len(names) != 1:
        return None
    try:
        return parse_record_name(names[0])
    except BlocksError:
        return None


def skipped_reason(aln) -> str:
    """Why the renaming step gave nothing for the fragment ``aln``, as loaded: a key of :data:`SKIPPED_REASONS`."""
    species = [name.split(NONCDS_SEPARATOR)[0] for name in aln.names]
    counts = [species.count(name) for name in SPECIES]
    if min(counts) == 0:
        return NO_RECORD
    if max(counts) > 1:
        return SEVERAL_RECORDS
    return NOT_RENAMED


def unmasked_human_bases(aln) -> int:
    """A, C, G and T in the Human records of a fragment as loaded: not the gaps, not the masked bases."""
    total = 0
    for name, seq in aln.to_dict().items():
        if name.split(NONCDS_SEPARATOR)[0] == HUMAN:
            total += sum(seq.count(base) for base in "ACGT")
    return total


def human_base_index(aln) -> numpy.ndarray:
    """For every column of a renamed fragment, the number of Human bases before it; one entry more than columns.

    A masked base (``?``) is a base of the genome and counts; a gap does not.
    """
    is_gap = numpy.asarray(aln.get_gap_array(include_ambiguity=False))[aln.names.index(HUMAN_NAME)]
    return numpy.concatenate(([0], numpy.cumsum(~is_gap)))


def stretch_rows(fragment: str, aln, record, stretches, aln_start: int) -> list[tuple]:
    """The rows of the stretches of one fragment; ``aln_start`` is where its filtered block begins in the file."""
    index = human_base_index(aln) if record is not None else None
    if index is not None and int(index[-1]) != record.stop - record.start:
        record = None  # the Human record is not as long as its name says: it cannot be placed
    rows = []
    for start, stop in stretches:
        aln_stop = aln_start + stop - start
        if record is None:
            rows.append((fragment, "", "", "", aln_start, aln_stop))
        else:
            # a stretch holds no gap, so its Human bases are consecutive
            genome_start, genome_stop = genome_interval(record, int(index[start]), int(index[stop]))
            rows.append((fragment, record.strand, genome_start, genome_stop, aln_start, aln_stop))
        aln_start = aln_stop
    return rows


def filter_region(in_dstore, motif_length: int, flank: int):
    """(filtered blocks, stretch rows, fragments that could not be placed, skipped) of the fragments of one raw folder.

    ``skipped`` says what was read and left out by the renaming step: ``{"fragments": <number read>,
    <reason>: [<fragments>, <unmasked Human bases>]}`` for the reasons of :data:`SKIPPED_REASONS`.
    """
    loader = get_app("load_aligned", moltype="dna")
    rename = apps.renamer_noncds_aligned()
    blocks, rows, not_placed = [], [], []
    skipped = {"fragments": 0, **{reason: [0, 0] for reason in SKIPPED_REASONS}}
    length = 0
    for member in in_dstore[:]:
        raw = loader(member)
        if not raw:
            continue
        skipped["fragments"] += 1
        aln = rename(raw)
        if not aln:
            # not one record of each species: counted, and nothing of the fragment is kept
            reason = skipped_reason(raw)
            skipped[reason][0] += 1
            skipped[reason][1] += unmasked_human_bases(raw)
            continue
        block = filter_block(aln, motif_length, flank)
        if block is None:
            continue
        new = stretch_rows(member.unique_id, aln, human_record(raw), block.stretches, length)
        if new[0][1] == "":
            not_placed.append(member.unique_id)
        rows.extend(new)
        blocks.append(block.aln)
        length += len(block.aln)
    return blocks, rows, not_placed, skipped


def write_stretches(path: Path, rows) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(STRETCH_COLUMNS)
        writer.writerows(rows)


def run(
    chrm: str,
    submodel: str,
    data_root: Path,
    regions=tuple(NONCDS_REGIONS),
    flank: int = GAP_FLANK,
    report: Callable[[str], None] | None = None,
) -> list[Path]:
    """Write the filtered alignment, its length and its stretches table for every region; return the alignments.

    ``report`` is called with one line per region that holds fragments whose Human record could not
    be placed on the genome, and one per reason fragments of the region were skipped for
    (:data:`SKIPPED_REASONS`). The stretches table of an earlier run is removed first, so a run that
    stops never leaves one that belongs to another alignment.
    """
    motif_length = MOTIF_LENGTH[check_submodel(submodel)]
    check_flank(flank)
    report = report or (lambda line: None)
    concat = get_app("concat", moltype="dna")
    written = []
    for region in regions:
        check_coordinate_named(raw_dir(data_root, region, chrm), region)
        table_out = stretches_csv(data_root, region, chrm, submodel, flank)
        table_out.unlink(missing_ok=True)
        in_dstore = open_fasta_store(raw_dir(data_root, region, chrm))
        blocks, rows, not_placed, skipped = filter_region(in_dstore, motif_length, flank)
        alns = concat(blocks)

        file_out = filtered_fasta(data_root, region, chrm, submodel, flank)
        file_out.parent.mkdir(parents=True, exist_ok=True)
        alns.write(str(file_out))
        write_alnstat(alnstat_path(data_root, region, chrm, submodel, flank), len(alns))
        write_stretches(table_out, rows)
        if not_placed:
            report(
                f"{region}: {len(not_placed)} fragments have a Human record that cannot be placed on the genome "
                f"(for example {not_placed[0]}); their rows of {table_out.name} have no coordinates"
            )
        for reason, text in SKIPPED_REASONS.items():
            fragments, bases = skipped[reason]
            if fragments:
                report(
                    f"{region}: {fragments} of {skipped['fragments']} fragments were skipped because {text}; "
                    f"they hold {bases} unmasked Human bases"
                )
        written.append(file_out)
    return written
