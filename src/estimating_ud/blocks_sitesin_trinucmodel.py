"""Blocks of the filtered alignments: U_T on the sites in the trinucleotide model (docs/human_seqtodo_plan.md, chunk 6).

The trinucleotide model is fitted on ``<region>/chrm<chr>/trinucleotide_filtered.fa``. That file is
what stage 1 (cds) and stage 3 (every other region) keep of the raw fragments in
``<region>/alldata_chrm<chr>/``, concatenated, so it no longer says where one stretch of sequence
ends and the next begins. Here the kept columns are found again in each fragment, as blocks:

1. A fragment is used only if it holds exactly one Human, one Chimpanzee and one Orangutan record
   (:func:`one_to_one`). Records of other species are ignored. This is what the renamers of
   :mod:`estimating_ud.apps` keep.
2. The columns of the alignment are read in triplets from the first column; a trailing partial
   triplet is never read. A triplet is good when all nine of its characters (three columns by three
   species) are A, C, G or T. **A block is a run of consecutive good triplets**
   (:func:`good_triplet_blocks`). It holds no gap in any species, so its Human bases are consecutive
   bases of the genome.

The columns of the blocks of a fragment are exactly the columns ``omit_degenerates(motif_length=3)``
keeps of it; :class:`FilteredAlignment` checks that against the filtered file, column by column.

A block is then cut into pieces that are read in one direction and lie in one exon:

- a utr5 or utr3 block is cut where the strand of the genes that own the positions changes
  (:func:`strand_pieces`; 1, -1, or 0 where genes of both strands give the position to the same
  region), and each piece is read in the direction of its gene, a strand-0 piece on the plus strand;
- a cds block is cut at the exon junctions of its gene (:func:`cut_at_junctions`); cds is stored in
  the direction of the gene already;
- a block of any other region is one piece, read on the plus strand.

The trinucleotides of a piece are counted by :func:`estimating_ud.triplet_counts.count_block`, with
a window that stays inside the piece: a piece of L bases gives L - 2 trinucleotides and its length L.
"""

from __future__ import annotations

import re
from bisect import bisect_right
from pathlib import Path
from typing import NamedTuple, Sequence

import numpy

from estimating_ud import triplet_counts
from estimating_ud.genic_coords import Gene, Interval, merge
from estimating_ud.triplet_coords import Block

# the regions this method counts, in the order of the rows of its tables: the regions with a constraint
REGIONS = ("cds", "utr5", "utr3", "introns", "intronsAR", "proximal5IG", "proximal3IG", "distalIG")
# read in the direction of their gene, the strand decided position by position (decision 4)
UTR_REGIONS = ("utr5", "utr3")

SPECIES = {"homo_sapiens": "Human", "pan_troglodytes": "Chimpanzee", "pongo_abelii": "Orangutan"}
NAMES = tuple(SPECIES.values())
HUMAN = "homo_sapiens"
# what separates the species from the rest of a record name: cds files and every other region
CDS_SEPARATOR, NONCDS_SEPARATOR = "-", ":"
RECORD_NAME = re.compile(rf"^{HUMAN}:(?P<chrm>[^:]+):(?P<start>\d+)-(?P<stop>\d+):(?P<strand>-?1)$")
GAP = ord("-")


class BlocksError(RuntimeError):
    """The blocks cannot be built, or they are not the filtered alignment."""


# ---------------------------------------------------------------- one fragment


def read_fasta(path: Path) -> list[tuple[str, bytes]]:
    """(name, sequence in upper case without line breaks) of every record of a fasta file."""
    records = []
    for chunk in Path(path).read_bytes().split(b">")[1:]:
        name, _, seq = chunk.partition(b"\n")
        records.append((name.decode().strip(), seq.replace(b"\n", b"").replace(b"\r", b"").upper()))
    return records


def one_to_one(records: Sequence[tuple[str, bytes]], separator: str) -> dict[str, tuple[str, bytes]] | None:
    """``{"Human": (record name, sequence), "Chimpanzee": ..., "Orangutan": ...}``, or None.

    None when one of the three species is missing or has more than one record. ``separator`` is what
    follows the species in a record name (``-`` in cds files, ``:`` in every other region).
    """
    found: dict[str, list[tuple[str, bytes]]] = {name: [] for name in NAMES}
    for name, seq in records:
        species = SPECIES.get(name.split(separator)[0])
        if species is not None:
            found[species].append((name, seq))
    if any(len(hits) != 1 for hits in found.values()):
        return None
    return {species: hits[0] for species, hits in found.items()}


def good_triplet_blocks(seqs: Sequence[bytes | str]) -> list[Interval]:
    """Blocks of one alignment as ``[start, stop)`` column pairs, in order.

    ``seqs`` are the aligned sequences that must all hold a base (the three species). Triplets are
    read from the first column; a block is a run of consecutive triplets in which every character of
    every sequence is A, C, G or T. Start and stop are multiples of three.
    """
    lengths = {len(seq) for seq in seqs}
    if len(lengths) != 1:
        msg = f"the sequences of an alignment have different lengths: {sorted(lengths)}"
        raise ValueError(msg)
    n_triplets = lengths.pop() // 3
    if n_triplets == 0:
        return []
    good = numpy.ones(3 * n_triplets, dtype=bool)
    for seq in seqs:
        good &= triplet_counts.encode(seq)[: 3 * n_triplets] != triplet_counts.UNKNOWN
    triplet = good.reshape(n_triplets, 3).all(axis=1)
    # where a run of good triplets begins and ends: every change of ``triplet``, the two ends included
    edges = numpy.flatnonzero(numpy.diff(numpy.concatenate(([0], triplet.astype(numpy.int8), [0]))))
    return [(3 * int(first), 3 * int(last)) for first, last in zip(edges[::2], edges[1::2])]


def kept_columns(seq: bytes | str, blocks: Sequence[Interval]) -> bytes:
    """The characters of ``seq`` in the columns of ``blocks``, joined: what the filter keeps of it."""
    if isinstance(seq, str):
        seq = seq.encode("ascii")
    return b"".join(seq[start:stop] for start, stop in blocks)


class Record(NamedTuple):
    """Where the Human record of a non-cds fragment lies: ``[start, stop)`` on the plus strand."""

    chrm: str
    start: int
    stop: int
    strand: int


def parse_record_name(name: str) -> Record:
    match = RECORD_NAME.match(name)
    if match is None:
        msg = f"{name!r} is not a Human record name of the form {HUMAN}:<chr>:<start>-<stop>:<strand>"
        raise BlocksError(msg)
    return Record(match["chrm"], int(match["start"]), int(match["stop"]), int(match["strand"]))


def ungapped_index(aligned: bytes) -> numpy.ndarray:
    """For every column, the number of characters of ``aligned`` before it that are not a gap.

    One entry more than columns: the last is the length of the sequence without gaps. A masked base
    (``?``) is a base of the genome and counts.
    """
    is_base = numpy.frombuffer(aligned, dtype=numpy.uint8) != GAP
    return numpy.concatenate(([0], numpy.cumsum(is_base)))


def genome_interval(record: Record, first: int, last: int) -> Interval:
    """Plus-strand ``[start, stop)`` of the bases ``first`` to ``last`` (not included) of a record.

    The bases are numbered along the record as it is written, without gaps. A minus-strand record is
    the reverse complement of the genome, so its first base is the last position of its interval.
    """
    if record.strand == 1:
        return record.start + first, record.start + last
    return record.stop - last, record.stop - first


# ---------------------------------------------------------------- the direction a UTR block is read in


class StrandMap:
    """The strand of the genes that own each UTR position: 1, -1 or 0 (genes of both strands)."""

    def __init__(self, blocks: Sequence[Block]):
        self.blocks = sorted(blocks)
        self.stops = [block.stop for block in self.blocks]

    def pieces(self, start: int, stop: int) -> list[Block]:
        """``[start, stop)`` cut where the strand changes; touching stretches of one strand are one piece.

        Raises :class:`BlocksError` if a position of the interval has no strand, that is, lies in no
        UTR of the region.
        """
        out: list[Block] = []
        at = start
        i = bisect_right(self.stops, start)
        while at < stop and i < len(self.blocks) and self.blocks[i].start <= at:
            block = self.blocks[i]
            end = min(stop, block.stop)
            if out and out[-1].strand == block.strand:
                out[-1] = Block(out[-1].start, end, block.strand)
            else:
                out.append(Block(at, end, block.strand))
            at = end
            i += 1
        if at < stop:
            msg = f"position {at} of the block {start}-{stop} lies in no UTR of the annotation: it has no strand"
            raise BlocksError(msg)
        return out


def reverse_complement(codes: numpy.ndarray) -> numpy.ndarray:
    return 3 - codes[::-1]


def oriented(codes: numpy.ndarray, record_strand: int, read_strand: int) -> numpy.ndarray:
    """Bases written on ``record_strand`` as they read on ``read_strand`` (0 reads as the plus strand)."""
    return codes if record_strand == (read_strand or 1) else reverse_complement(codes)


def noncds_pieces(
    human: bytes, record: Record, blocks: Sequence[Interval], strands: StrandMap | None = None
) -> list[tuple[Interval, numpy.ndarray]]:
    """(plus-strand interval, bases in the direction they are read in) of every piece of a fragment.

    ``human`` is the aligned Human record and ``blocks`` its blocks in columns. Without ``strands``
    each block is one piece, read on the plus strand. With ``strands`` (utr5, utr3) a block is cut
    where the strand of its genes changes and each piece is read in the direction of its gene.
    """
    index = ungapped_index(human)
    if int(index[-1]) != record.stop - record.start:
        msg = f"a Human record of {int(index[-1])} bases is named {record.start}-{record.stop}"
        raise BlocksError(msg)
    codes = triplet_counts.encode(human)
    pieces = []
    for first_column, last_column in blocks:
        start, stop = genome_interval(record, int(index[first_column]), int(index[last_column]))
        if stop - start != last_column - first_column:
            msg = f"the block in columns {first_column}-{last_column} holds a gap in the Human record"
            raise BlocksError(msg)
        block_codes = codes[first_column:last_column]
        for piece in strands.pieces(start, stop) if strands else [Block(start, stop, 1)]:
            # the block as written runs from ``start`` up on a plus record and from ``stop`` down on a minus one
            offset = piece.start - start if record.strand == 1 else stop - piece.stop
            written = block_codes[offset : offset + piece.length]
            pieces.append(((piece.start, piece.stop), oriented(written, record.strand, piece.strand)))
    return pieces


# ---------------------------------------------------------------- cds: the exons of one gene


def coding_pieces(gene: Gene) -> list[Interval]:
    """The coding pieces of a gene in the order they are read: reversed for a minus-strand gene."""
    pieces = merge(gene.cds)
    return pieces if gene.strand == 1 else pieces[::-1]


def coding_sequence(gene: Gene, genome: numpy.ndarray) -> numpy.ndarray:
    """The coding sequence of a gene cut out of the genome, in the direction of the gene (codes)."""
    pieces = merge(gene.cds)
    if not pieces:
        return numpy.zeros(0, dtype=numpy.uint8)
    joined = numpy.concatenate([genome[start:stop] for start, stop in pieces])
    return joined if gene.strand == 1 else reverse_complement(joined)


def exon_ends(gene: Gene) -> list[int]:
    """Where each coding piece ends, counted in bases along the coding sequence in the gene's direction."""
    ends, at = [], 0
    for start, stop in coding_pieces(gene):
        at += stop - start
        ends.append(at)
    return ends


def cut_at_junctions(first: int, last: int, ends: Sequence[int]) -> list[Interval]:
    """Bases ``first`` to ``last`` of a coding sequence, cut where one exon ends and the next begins."""
    cuts = [end for end in ends if first < end < last]
    return list(zip([first, *cuts], [*cuts, last]))


def coding_interval(gene: Gene, first: int, last: int) -> Interval:
    """Plus-strand ``[start, stop)`` of the coding bases ``first`` to ``last``, which lie in one exon."""
    at = 0
    for start, stop in coding_pieces(gene):
        length = stop - start
        if at <= first and last <= at + length:
            if gene.strand == 1:
                return start + (first - at), start + (last - at)
            return stop - (last - at), stop - (first - at)
        at += length
    msg = f"{gene.stable_id}: coding bases {first}-{last} do not lie in one exon"
    raise BlocksError(msg)


def cds_pieces(
    human: bytes | str, gene: Gene, blocks: Sequence[Interval]
) -> list[tuple[Interval, numpy.ndarray]]:
    """(plus-strand interval, bases in the gene's direction) of every piece of one aligned gene.

    ``human`` is the Human sequence of the codon alignment of the gene, which without its gaps is
    the start of the gene's coding sequence. Each block is cut at the exon junctions.
    """
    if isinstance(human, str):
        human = human.encode("ascii")
    index = ungapped_index(human)
    codes = triplet_counts.encode(human)
    ends = exon_ends(gene)
    pieces = []
    for first_column, last_column in blocks:
        first, last = int(index[first_column]), int(index[last_column])
        if last - first != last_column - first_column:
            msg = f"{gene.stable_id}: the block in columns {first_column}-{last_column} holds a gap in the Human sequence"
            raise BlocksError(msg)
        for piece_first, piece_last in cut_at_junctions(first, last, ends):
            written = codes[first_column + (piece_first - first) : first_column + (piece_last - first)]
            pieces.append((coding_interval(gene, piece_first, piece_last), written))
    return pieces


# ---------------------------------------------------------------- adding up the pieces of a region


class RegionBlocks:
    """The pieces of one region on one chromosome, added up as they come."""

    def __init__(self, chrom_length: int | None = None):
        self.table = numpy.zeros(len(triplet_counts.TRINUCLEOTIDES), dtype=numpy.int64)
        self.n_fragments = self.n_blocks = self.length = 0
        # how many pieces hold each position of the chromosome (decision 13: counted every time)
        self.held = None if chrom_length is None else numpy.zeros(chrom_length, dtype=numpy.uint8)

    def add(self, pieces: Sequence[tuple[Interval, numpy.ndarray]]) -> None:
        """Add the pieces of one fragment or gene; ``pieces`` may be empty."""
        if not pieces:
            return
        self.n_fragments += 1
        for (start, stop), codes in pieces:
            if stop - start != len(codes):
                msg = f"a piece of {len(codes)} bases is placed at {start}-{stop}"
                raise BlocksError(msg)
            counts, length = triplet_counts.count_block(codes, Block(0, len(codes), 1))
            self.table += counts
            self.length += length
            self.n_blocks += 1
            if self.held is not None:
                if not 0 <= start < stop <= len(self.held):
                    msg = f"a piece at {start}-{stop} is outside a chromosome of {len(self.held)} bases"
                    raise BlocksError(msg)
                view = self.held[start:stop]
                view[view < 255] += 1

    @property
    def n_triplets(self) -> int:
        return int(self.table.sum())

    def held_twice(self) -> tuple[int, int] | None:
        """(distinct positions, positions held by more than one piece), or None if not followed."""
        if self.held is None:
            return None
        return int((self.held > 0).sum()), int((self.held > 1).sum())


# ---------------------------------------------------------------- the check against the filtered file


class FilteredAlignment:
    """``trinucleotide_filtered.fa`` of one region, read from the start as the blocks are found.

    Stages 1 and 3 concatenate what they keep of each fragment in the order of the data store. Each
    call of :meth:`take` compares the kept columns of the next fragment, in the three species, with
    the next stretch of the file; :meth:`finish` checks that nothing of the file is left.
    """

    def __init__(self, path: Path, region: str = ""):
        self.path, self.region = Path(path), region
        records = dict(read_fasta(self.path))
        if sorted(records) != sorted(NAMES):
            msg = f"{self.path} holds the sequences {sorted(records)}, expected {sorted(NAMES)}"
            raise BlocksError(msg)
        self.seqs = records
        self.length = len(records["Human"])
        if any(len(seq) != self.length for seq in records.values()):
            msg = f"{self.path}: the three sequences have different lengths"
            raise BlocksError(msg)
        self.at = 0

    def take(self, fragment: str, kept: dict[str, bytes]) -> None:
        """Raise unless ``kept`` (species: kept columns) is the next stretch of the file."""
        size = len(kept["Human"])
        for species in NAMES:
            found, expected = kept[species], self.seqs[species][self.at : self.at + size]
            if found != expected:
                same = next((i for i, (a, b) in enumerate(zip(found, expected)) if a != b), min(len(found), len(expected)))
                msg = (
                    f"{self.region}: the blocks of {fragment} are not the next {size} columns of {self.path}: "
                    f"{species} differs at column {self.at + same} of the file ({same} columns into the fragment)"
                )
                if len(expected) < size:
                    msg += f"; the file ends after {len(expected)} of them"
                raise BlocksError(msg)
        self.at += size

    def finish(self, stated_length: int | None = None) -> None:
        """Raise unless the whole file was taken and its length is ``stated_length`` (the alnstat file)."""
        if self.at != self.length:
            msg = f"{self.region}: the blocks hold {self.at} columns, {self.path} holds {self.length}"
            raise BlocksError(msg)
        if stated_length is not None and stated_length != self.length:
            msg = f"{self.region}: {self.path} holds {self.length} columns, its alnstat file says {stated_length}"
            raise BlocksError(msg)
