"""The filter of the non-cds alignment blocks: nothing is kept within a flank of a gap.

Stage 3 passes every raw fragment (one block of the Ensembl alignment, renamed to Human, Chimpanzee
and Orangutan) through :func:`filter_block`:

1. A gap is a column with ``-`` in one, two or all three species. A masked base (``?``) is not a gap.
   Every run of gap columns is widened by ``flank`` columns on each side, whatever those columns
   hold (a ``?`` column counts as one of them). What is left between the widened runs are the
   **slices**. The two ends of the block are not gaps: nothing is removed there.
2. Each slice goes through cogent3's ``omit_degenerates``, which drops the columns that hold a
   ``?`` or any other symbol than A, C, G, T. With ``motif_length=3`` it drops whole trinucleotides,
   read from the first column of the slice, and the one or two columns left over at its end.
3. What survives of the slices is joined end to end: the filtered block.

``omit_degenerates`` does not say which columns it kept, so they are worked out here a second time
(:func:`kept_stretches`), as **stretches**: runs of consecutive kept columns. A stretch holds no gap
in any species, so its Human bases are consecutive bases of the genome. :func:`filter_block` raises
unless the columns of the stretches are the filtered block, letter by letter in every sequence.
"""

from __future__ import annotations

from typing import NamedTuple

import numpy
from cogent3 import get_app

Interval = tuple[int, int]  # [start, stop) in alignment columns


class FlankFilterError(RuntimeError):
    """The stretches worked out here are not what ``omit_degenerates`` kept."""


def runs(mask: numpy.ndarray) -> list[Interval]:
    """``[start, stop)`` of every run of True in ``mask``, in order."""
    edges = numpy.flatnonzero(numpy.diff(numpy.concatenate(([0], numpy.asarray(mask, dtype=numpy.int8), [0]))))
    return [(int(start), int(stop)) for start, stop in zip(edges[::2], edges[1::2])]


def widen(mask: numpy.ndarray, flank: int) -> numpy.ndarray:
    """``mask`` with ``flank`` more positions set on each side of every run of True."""
    out = numpy.array(mask, dtype=bool)
    if flank < 0:
        msg = f"the flank is a number of columns, 0 or more, not {flank!r}"
        raise ValueError(msg)
    marked = numpy.flatnonzero(out)
    last = len(out) - 1
    for distance in range(1, flank + 1):
        # a position clipped to an end lies closer to the gap than ``distance``: it is within the flank too
        out[numpy.minimum(marked + distance, last)] = True
        out[numpy.maximum(marked - distance, 0)] = True
    return out


def gap_columns(aln) -> numpy.ndarray:
    """True for every column that holds ``-`` in at least one sequence. ``?`` is not a gap."""
    # by default cogent3 counts the missing character ? as a gap: every masked repeat would be one
    return numpy.asarray(aln.get_gap_array(include_ambiguity=False)).any(axis=0)


def slices(aln, flank: int) -> list[Interval]:
    """The runs of columns of ``aln`` that lie more than ``flank`` columns from every gap."""
    return runs(~widen(gap_columns(aln), flank))


def kept_stretches(aln, motif_length: int, flank: int) -> list[Interval]:
    """The columns :func:`filter_block` keeps of ``aln``, as runs of consecutive columns.

    Inside each slice the motifs are read from its first column; a motif is kept when every character
    of every sequence in it is A, C, G or T. Two slices never touch, so a stretch lies in one slice.
    """
    # the canonical characters come first in a cogent3 alphabet, then the gap, then the ambiguity codes
    canonical = (numpy.asarray(aln.array_seqs) < len(aln.moltype.alphabet)).all(axis=0)
    kept = numpy.zeros(len(aln), dtype=bool)
    for start, stop in slices(aln, flank):
        n_motifs = (stop - start) // motif_length
        end = start + n_motifs * motif_length
        good = canonical[start:end].reshape(n_motifs, motif_length).all(axis=1)
        kept[start:end] = numpy.repeat(good, motif_length)
    return runs(kept)


class FilteredBlock(NamedTuple):
    """What :func:`filter_block` keeps of one block."""

    aln: object  # the filtered alignment, same sequence names as the block
    stretches: list[Interval]  # its columns in the block, in order; their lengths add up to len(aln)


def _same_columns(aln, stretches: list[Interval], filtered) -> bool:
    columns = numpy.concatenate([numpy.arange(start, stop) for start, stop in stretches])
    if len(columns) != len(filtered) or set(filtered.names) != set(aln.names):
        return False
    expected = numpy.asarray(aln.array_seqs)[:, columns]
    found = numpy.asarray(filtered.array_seqs)
    rows = [filtered.names.index(name) for name in aln.names]
    return bool(numpy.array_equal(found[rows], expected))


def filter_block(aln, motif_length: int = 1, flank: int = 6) -> FilteredBlock | None:
    """The filtered block and its stretches, or None when no column survives.

    ``aln`` is one alignment block with the sequences to keep (stage 3: Human, Chimpanzee, Orangutan).
    ``motif_length`` is 1 or 3 (:data:`estimating_ud.regions.MOTIF_LENGTH`), ``flank`` the number of
    columns removed on each side of every gap. Raises :class:`FlankFilterError` if the stretches are
    not the filtered block.
    """
    omit = get_app("omit_degenerates", moltype="dna", motif_length=motif_length)
    kept = [part for start, stop in slices(aln, flank) if (part := omit(aln[start:stop]))]
    if not kept:
        return None
    filtered = get_app("concat", moltype="dna")(kept)
    if not filtered:
        msg = f"the slices of {aln.source!r} could not be joined: {filtered}"
        raise FlankFilterError(msg)
    # concat gives its result no source; without one the block cannot go through another cogent3 app
    filtered.source = aln.source
    stretches = kept_stretches(aln, motif_length, flank)
    if not _same_columns(aln, stretches, filtered):
        msg = (
            f"{aln.source!r}: the {len(stretches)} stretches found with motif length {motif_length} and "
            f"flank {flank} are not the {len(filtered)} columns omit_degenerates kept of the slices"
        )
        raise FlankFilterError(msg)
    return FilteredBlock(filtered, stretches)
