"""Trinucleotide tables of the blocks of the Human genome (docs/by_chromosome/human_seqtodo_plan.md, chunks 3 and 4).

A block comes from :mod:`estimating_ud.triplet_coords`: one continuous stretch of a chromosome that
belongs to a single region. Here its sequence is read from the Human genome of the install and its
trinucleotides are counted. Decisions taken 2026-12-07 (recorded in the plan):

4. A cds, utr5 or utr3 block of a minus-strand gene (strand -1) is reverse-complemented before it is
   counted, so it is read in the direction of its gene. Every other block is counted as stored, on
   the plus strand. That includes the strand-0 blocks, where genes of both strands share the
   position: they are read on the strand the genome sequence is recorded on. A strand-0 block is one
   block, so its positions are counted once, not once per gene.
6. The window of three bases stays inside the block: a block of length L gives L - 2 trinucleotides
   (none if L < 3) and its full length L. No window spans two blocks, so no trinucleotide that is
   not in the genome is counted and none is counted twice.

Only upper-case A, C, G and T are bases. Anything else (``N`` in the install) belongs to no region:
:func:`split_at_unknown` cuts a block into the pieces that hold bases only, and :func:`count_block`
refuses a block that still holds something else.

:func:`count_chromosome` adds the tables and the lengths of all blocks of each region. It refuses to
return them unless the lengths of all regions add up to the number of A, C, G and T of the
chromosome, which, the blocks being disjoint, means every base was counted exactly once.
"""

from __future__ import annotations

from pathlib import Path
from typing import Callable, NamedTuple, Sequence

import numpy

from estimating_ud.triplet_coords import Block

BASES = "ACGT"
TRINUCLEOTIDES = tuple(a + b + c for a in BASES for b in BASES for c in BASES)  # the order of a table
UNKNOWN = 4  # code of everything that is not A, C, G or T
_CODES = numpy.full(256, UNKNOWN, dtype=numpy.uint8)
for _code, _base in enumerate(BASES):
    _CODES[ord(_base)] = _code


def encode(sequence: str | bytes) -> numpy.ndarray:
    """One code per position: 0, 1, 2, 3 for A, C, G, T and 4 for anything else."""
    if isinstance(sequence, str):
        sequence = sequence.encode("ascii")
    return _CODES[numpy.frombuffer(sequence, dtype=numpy.uint8)]


def open_sequences(config, genome_name: str) -> Callable[[str], numpy.ndarray]:
    """Function giving one chromosome of the installed genome, plus strand, as :func:`encode` codes.

    The store is the one ``ensembl_tui._genome.load_genome`` reads (``genome-seqs.c3h5u``); it is
    opened read-only.
    """
    import cogent3_h5seqs
    from ensembl_tui import _genome as eti_genome

    path = Path(config.installed_genome(species=genome_name)) / eti_genome.SEQ_STORE_NAME
    store = cogent3_h5seqs.load_seqs_data_unaligned(path, mode="r")
    return lambda seqid: encode(store.get_seq_bytes(seqid=str(seqid)))


def _piece(codes: numpy.ndarray, block: Block) -> numpy.ndarray:
    if not 0 <= block.start < block.stop <= len(codes):
        msg = f"block {block.start}-{block.stop} is empty or outside a sequence of length {len(codes)}"
        raise ValueError(msg)
    return codes[block.start:block.stop]


def split_at_unknown(codes: numpy.ndarray, block: Block) -> list[Block]:
    """The pieces of a block that hold only A, C, G and T, in order; each keeps the strand of the block."""
    known = _piece(codes, block) != UNKNOWN
    if known.all():
        return [block]
    # positions where a run of bases begins and ends: every change of ``known``, the two ends included
    edges = numpy.flatnonzero(numpy.diff(numpy.concatenate(([0], known.astype(numpy.int8), [0]))))
    return [
        Block(block.start + int(first), block.start + int(last), block.strand)
        for first, last in zip(edges[::2], edges[1::2])
    ]


def count_block(codes: numpy.ndarray, block: Block) -> tuple[numpy.ndarray, int]:
    """(trinucleotide table, length) of one block.

    The table holds the number of times each of :data:`TRINUCLEOTIDES` begins inside the block with
    its three bases inside it, read in the direction of the gene for a block of strand -1 and on the
    plus strand otherwise. ``codes`` is the chromosome from :func:`encode`.
    """
    if block.strand not in (1, -1, 0):
        msg = f"strand must be 1, -1 or 0, got {block.strand!r}"
        raise ValueError(msg)
    piece = _piece(codes, block)
    if (piece == UNKNOWN).any():
        msg = f"block {block.start}-{block.stop} holds positions that are not A, C, G or T; cut it with split_at_unknown"
        raise ValueError(msg)
    if block.strand == -1:
        piece = 3 - piece[::-1]  # reverse complement: A <-> T, C <-> G
    if len(piece) < 3:
        return numpy.zeros(len(TRINUCLEOTIDES), dtype=numpy.int64), len(piece)
    index = piece[:-2] * 16 + piece[1:-1] * 4 + piece[2:]  # at most 63, so it fits the uint8 of the codes
    return numpy.bincount(index, minlength=len(TRINUCLEOTIDES)).astype(numpy.int64), len(piece)


class RegionCount(NamedTuple):
    """All blocks of one region on one chromosome, added up."""

    n_blocks: int  # blocks after cutting at unknown bases
    length: int  # bases in those blocks
    table: numpy.ndarray  # trinucleotides counted, in the order of TRINUCLEOTIDES

    @property
    def n_triplets(self) -> int:
        return int(self.table.sum())


def count_region(codes: numpy.ndarray, blocks: Sequence[Block]) -> RegionCount:
    """Add the tables and lengths of ``blocks``, each cut at unknown bases first."""
    table = numpy.zeros(len(TRINUCLEOTIDES), dtype=numpy.int64)
    n_blocks = length = 0
    for block in blocks:
        for piece in split_at_unknown(codes, block):
            counts, piece_length = count_block(codes, piece)
            table += counts
            length += piece_length
            n_blocks += 1
    return RegionCount(n_blocks, length, table)


def count_chromosome(codes: numpy.ndarray, blocks: dict[str, Sequence[Block]]) -> dict[str, RegionCount]:
    """The :class:`RegionCount` of every region of one chromosome.

    ``blocks`` are the blocks of :func:`estimating_ud.triplet_coords.build_blocks`, which share no
    position and cover the chromosome. Raises unless the region lengths add up to the number of
    A, C, G and T in ``codes``.
    """
    counts = {region: count_region(codes, region_blocks) for region, region_blocks in blocks.items()}
    counted = sum(count.length for count in counts.values())
    known = int((codes != UNKNOWN).sum())
    if counted != known:
        msg = f"the regions hold {counted} bases, the chromosome {known} A, C, G and T"
        raise RuntimeError(msg)
    return counts


def table_as_dict(table: numpy.ndarray) -> dict[str, int]:
    """The trinucleotides that were found, with their counts."""
    return {name: int(count) for name, count in zip(TRINUCLEOTIDES, table) if count}
