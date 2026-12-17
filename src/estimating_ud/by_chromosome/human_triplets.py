"""Count the trinucleotides of every genomic region on the Human genome (docs/by_chromosome/human_seqtodo_plan.md, chunk 4).

One chromosome is split into blocks per region (:mod:`estimating_ud.triplet_coords`), the
trinucleotides of every block are counted (:mod:`estimating_ud.triplet_counts`) and the blocks of
each region are added up. Only the install is read: the Human genome sequence, the gene annotation
and the repeat annotation. No alignment or raw fragment enters, and no sequence is pasted.

The table has one row per region, in the order of ``triplet_coords.REGIONS``:

    Region, Chromosome, n_blocks, length, n_triplets, AAA, AAC, ..., TTT

``length`` is the number of A, C, G and T in the blocks of the region and ``n_triplets`` the number
of windows counted, two fewer per block than its length. cds, utr5 and utr3 are read in the
direction of their gene; every other region, and the positions genes of both strands share, on the
plus strand. ``other`` holds every base in none of the ten regions.
"""

from __future__ import annotations

import csv
from pathlib import Path

from estimating_ud import triplet_coords, triplet_counts
from estimating_ud.regions import human_triplets_csv

HEADER = ("Region", "Chromosome", "n_blocks", "length", "n_triplets", *triplet_counts.TRINUCLEOTIDES)


def table_rows(chrm: str, counts: dict[str, triplet_counts.RegionCount]) -> list[tuple]:
    """One row per region: the columns of :data:`HEADER`."""
    return [
        (region, chrm, count.n_blocks, count.length, count.n_triplets, *(int(n) for n in count.table))
        for region, count in counts.items()
    ]


def write_table(path: Path, chrm: str, counts: dict[str, triplet_counts.RegionCount]) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(HEADER)
        writer.writerows(table_rows(chrm, counts))


def run(chrm: str, data_root: Path) -> Path:
    """Write ``<data root>/human_triplets/chrm<chr>.csv``; return its path."""
    data_root = Path(data_root)
    annot, genome_name, config = triplet_coords.open_install(data_root / "install")
    codes = triplet_counts.open_sequences(config, genome_name)(chrm)
    blocks = triplet_coords.chromosome_blocks(annot, chrm, len(codes), data_root)
    counts = triplet_counts.count_chromosome(codes, blocks)
    path = human_triplets_csv(data_root, chrm)
    write_table(path, chrm, counts)
    return path
