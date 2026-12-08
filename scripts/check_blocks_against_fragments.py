"""Check the blocks of estimating_ud.triplet_coords against the raw alignment fragments.

docs/human_seqtodo_plan.md, chunk 2. A check, not a pipeline step: it reads the raw fragments in
``<data root>/<region>/alldata_chrm<chr>`` and the install, and writes only the list file named
with ``--list``.

Non-cds regions. A Human record of a raw fragment is named ``homo_sapiens:<chr>:<start>-<stop>:<strand>``
(0-based, half-open; a record of strand -1 holds the reverse complement), so every base of it that
is not masked (``?``) can be placed on the genome. For each region the script reports:

- whether the placed bases equal the genome sequence (if they do not, the placement is wrong and
  nothing below can be trusted);
- in which chunk 1 region the unmasked bases fall. Bases outside the blocks of their own region are
  the list the plan asks for; ``--list`` writes them, one stretch per row, with the reason;
- how many masked bases fall inside the blocks of their own region (the blocks would then hold
  positions the extraction removed);
- how much of the blocks no fragment covers.

Two reasons are known for unmasked bases outside the blocks, both in the regions extracted with
``--mask_shadow`` (``intronsAR``, ``intergenicAR``):

- ``intronsAR`` was extracted from whole gene spans, so focal repeats inside exons are unmasked;
  the blocks keep focal repeats inside introns only (decision 2 of the plan).
- A Human record with no focal repeat at all is left entirely unmasked, not entirely masked:
  ``cogent3`` ``Sequence.with_masked_annotations`` returns the sequence unchanged when it finds no
  feature, also with ``shadow=True``.

A fragment can hold several Human records: the one that was asked for and copies of it elsewhere in
the genome that the EPO alignment put in the same block. A record counts as asked for when it lies
inside the interval the fragment was extracted for (in the file name, or the gene span for
``intronsAR``). ``ud human-seq`` and the filtering stage skip every fragment with more than one
Human record, so the fragments with exactly one are reported on their own.

cds. The raw files are named by gene and carry no positions. For each file the canonical coding
pieces of the gene are cut out of the genome, joined in the direction of the gene and compared with
the Human sequence of the file.

    python scripts/check_blocks_against_fragments.py                       # chromosomes 21 and 22
    python scripts/check_blocks_against_fragments.py --chrm 22 --list outside.tsv
"""

from __future__ import annotations

import argparse
import re
from pathlib import Path

import numpy

from estimating_ud import triplet_coords as tc
from estimating_ud.config import data_root
from estimating_ud.genic_coords import genes_from_connection, merge, subtract, total
from estimating_ud.regions import raw_dir

NONCDS = [region for region in tc.REGIONS if region not in ("cds", "other")]
HUMAN = "homo_sapiens"
COMPLEMENT = bytes.maketrans(b"ACGTacgt", b"TGCAtgca")
MASK = ord("?")
FRAGMENT_NAME = re.compile(rf"^{HUMAN}-(?P<chrm>[^-]+)-(?P<start>\d+)-(?P<stop>\d+)(-\d+)?$")
RECORD_NAME = re.compile(rf"^{HUMAN}:(?P<chrm>[^:]+):(?P<start>\d+)-(?P<stop>\d+):(?P<strand>-?1)$")
LIST_HEADER = ("region", "chromosome", "fragment", "record", "human_records_in_fragment", "start", "stop", "falls_in",
               "reason")
SHADOW = ("intronsAR", "intergenicAR")  # extracted with --mask_shadow: only focal repeats are left unmasked
REASONS = ("focal repeat outside the blocks", "record without focal repeat, left unmasked", "unexplained")


def human_records(path: Path) -> list[tuple[str, bytes]]:
    """(name, sequence without line breaks) of every Human record of a fasta file."""
    records = []
    for chunk in path.read_bytes().split(b">")[1:]:
        if chunk.startswith(HUMAN.encode()):
            name, _, seq = chunk.partition(b"\n")
            records.append((name.decode().strip(), seq.replace(b"\n", b"")))
    return records


def on_plus_strand(seq: bytes, strand: int) -> numpy.ndarray:
    """An aligned record as the bases of the plus strand in genome order: gaps removed, masks kept."""
    seq = seq.replace(b"-", b"")
    if strand == -1:
        seq = seq.translate(COMPLEMENT)[::-1]
    return numpy.frombuffer(seq, dtype=numpy.uint8)


def runs(positions: numpy.ndarray, labels: numpy.ndarray):
    """(start, stop, label) of every stretch of consecutive positions with one label."""
    if not len(positions):
        return
    breaks = numpy.flatnonzero((numpy.diff(positions) != 1) | (numpy.diff(labels) != 0)) + 1
    for first, last in zip(numpy.r_[0, breaks], numpy.r_[breaks, len(positions)]):
        yield int(positions[first]), int(positions[last - 1]) + 1, int(labels[first])


def load_chromosome(root: Path, chrm: str):
    """(blocks, genes, genome as a byte array, True where a focal repeat lies) of one chromosome."""
    import cogent3_h5seqs
    from ensembl_tui import _genome as eti_genome

    annot, genome_name, config = tc.open_install(root / "install")
    store = cogent3_h5seqs.load_seqs_data_unaligned(
        Path(config.installed_genome(species=genome_name)) / eti_genome.SEQ_STORE_NAME, mode="r")
    genome = numpy.frombuffer(store.get_seq_bytes(seqid=chrm), dtype=numpy.uint8)
    genes = genes_from_connection(annot.genes.conn, chrm)
    blocks = tc.chromosome_blocks(annot, chrm, len(genome), root)
    focal = numpy.zeros(len(genome), dtype=bool)
    for start, stop in tc.load_repeats(annot.repeats.conn, chrm, root, annot.biotypes.distinct)[tc.FOCAL_REPEATS]:
        focal[start:stop] = True
    return blocks, genes, genome, focal


def label_positions(blocks, length: int) -> numpy.ndarray:
    """Index in ``tc.REGIONS`` of the region of every position."""
    labels = numpy.full(length, 255, dtype=numpy.uint8)
    for index, region in enumerate(tc.REGIONS):
        for block in blocks[region]:
            labels[block.start:block.stop] = index
    assert not (labels == 255).any()
    return labels


def check_region(root: Path, region: str, chrm: str, labels, genome, genes, focal, list_out) -> dict:
    """Place the Human records of one region on the genome; return the counts of the report."""
    own = tc.REGIONS.index(region)
    spans = {gene.stable_id: (gene.start, gene.stop) for gene in genes}
    unknown = numpy.isin(genome, numpy.frombuffer(b"ACGT", dtype=numpy.uint8), invert=True)
    in_blocks = (labels == own) & ~unknown
    covered = {"one": numpy.zeros(len(genome), dtype=bool), "any": numpy.zeros(len(genome), dtype=bool)}
    out = {
        "fragments": 0, "fragments_one_human": 0, "records_asked": 0, "records_copy_same_chrm": 0,
        "records_other_chrm": 0, "bad_length": 0, "mismatches": 0, "compared": 0, "extracted_twice": 0,
        "copy_bases": 0, "masked_inside": 0, "records_without_focal": 0,
        "reasons": numpy.zeros((len(REASONS), len(tc.REGIONS)), dtype=numpy.int64),
        "falls_in": {"one": numpy.zeros(len(tc.REGIONS), dtype=numpy.int64),
                     "several": numpy.zeros(len(tc.REGIONS), dtype=numpy.int64)},
    }
    for path in sorted(raw_dir(root, region, chrm).glob("*.fa")):
        records = human_records(path)
        out["fragments"] += 1
        kind = "one" if len(records) == 1 else "several"
        out["fragments_one_human"] += kind == "one"
        named = FRAGMENT_NAME.match(path.stem)
        if named:
            asked = (int(named["start"]), int(named["stop"])) if named["chrm"] == chrm else None
        else:
            asked = spans.get(re.sub(r"-\d+$", "", path.stem))  # intronsAR: <gene>[-<i>].fa
        if asked is None:
            raise ValueError(f"{path}: cannot tell which interval the fragment was extracted for")
        for name, seq in records:
            parsed = RECORD_NAME.match(name)
            if not parsed:
                raise ValueError(f"{path}: unexpected Human record name {name!r}")
            start, stop, strand = int(parsed["start"]), int(parsed["stop"]), int(parsed["strand"])
            bases = on_plus_strand(seq, strand)
            if len(bases) != stop - start:
                out["bad_length"] += 1
                continue
            unmasked = bases != MASK
            if parsed["chrm"] != chrm:
                out["records_other_chrm"] += 1
                continue
            reference = genome[start:stop]
            out["compared"] += int(unmasked.sum())
            out["mismatches"] += int((unmasked & (bases != reference)).sum())
            positions = start + numpy.flatnonzero(unmasked)
            if not (asked[0] <= start and stop <= asked[1]):
                out["records_copy_same_chrm"] += 1
                out["copy_bases"] += len(positions)
                continue
            out["records_asked"] += 1
            where = labels[positions]
            out["masked_inside"] += int((labels[start + numpy.flatnonzero(~unmasked)] == own).sum())
            # why an unmasked base can lie outside the blocks: 0, 1 or 2 in REASONS
            reason = numpy.full(len(positions), 2, dtype=numpy.uint8)
            if region in SHADOW:
                if focal[start:stop].any():
                    reason[focal[positions]] = 0
                else:
                    out["records_without_focal"] += 1
                    reason[:] = 1
            out["falls_in"][kind] += numpy.bincount(where, minlength=len(tc.REGIONS))
            out["extracted_twice"] += int(covered["any"][positions].sum())
            covered["any"][positions] = True
            if kind == "one":
                covered["one"][positions] = True
            outside = where != own
            for index in range(len(REASONS)):
                out["reasons"][index] += numpy.bincount(where[outside & (reason == index)], minlength=len(tc.REGIONS))
            if list_out is not None and outside.any():
                # one row per stretch with one region and one reason
                key = where[outside].astype(numpy.int64) * len(REASONS) + reason[outside]
                for first, last, code in runs(positions[outside], key):
                    list_out.write("\t".join(map(str, (region, chrm, path.name, name, len(records), first, last,
                                                       tc.REGIONS[code // len(REASONS)], REASONS[code % len(REASONS)]))) + "\n")
    out["block_bases"] = int(in_blocks.sum())
    out["covered_one"] = int((covered["one"] & in_blocks).sum())
    out["covered_any"] = int((covered["any"] & in_blocks).sum())
    out["unmasked_one"] = int(covered["one"].sum())
    return out


def report_region(region: str, chrm: str, out: dict, root: Path) -> list[str]:
    own = tc.REGIONS.index(region)
    lines = [
        f"{region} chromosome {chrm}: {out['fragments']} fragments, {out['fragments_one_human']} with one Human record; "
        f"Human records: {out['records_asked']} asked for, {out['records_copy_same_chrm']} copies on this chromosome "
        f"({out['copy_bases']} unmasked bases), {out['records_other_chrm']} on other chromosomes",
        f"  placement: {out['mismatches']} of {out['compared']} unmasked bases differ from the genome; "
        f"{out['bad_length']} records whose length is not stop - start; "
        f"{out['extracted_twice']} bases unmasked in more than one record asked for",
        f"  masked bases inside the {region} blocks: {out['masked_inside']}",
    ]
    for kind, label in (("one", "fragments with one Human record"), ("several", "fragments with several")):
        counts = out["falls_in"][kind]
        outside = int(counts.sum() - counts[own])
        detail = ", ".join(f"{tc.REGIONS[i]} {int(n)}" for i, n in enumerate(counts) if n and i != own)
        lines.append(f"  {label}: {int(counts[own])} unmasked bases inside the {region} blocks, {outside} outside"
                     + (f" ({detail})" if detail else ""))
    for index, reason in enumerate(REASONS):
        counts = out["reasons"][index]
        if counts.sum() or reason == "unexplained":
            detail = ", ".join(f"{tc.REGIONS[i]} {int(n)}" for i, n in enumerate(counts) if n)
            lines.append(f"  outside, all fragments, {reason}: {int(counts.sum())}" + (f" ({detail})" if detail else ""))
    if region in SHADOW:
        lines.append(f"  records asked for that hold no focal repeat: {out['records_without_focal']}")
    stat = root / region / f"chrm{chrm}" / "human_seq_alnstat.txt"
    if stat.exists():
        recorded = int(stat.read_text().split(":")[1])
        counted = int(out["falls_in"]["one"].sum())
        lines.append(f"  human_seq.fa holds {recorded} bases; the fragments with one Human record hold {counted} unmasked, "
                     f"{out['unmasked_one']} of them distinct positions")
    blocks = out["block_bases"]
    lines.append(
        f"  blocks: {blocks} bases (A, C, G, T); not covered by a fragment with one Human record: "
        f"{blocks - out['covered_one']} ({100 * (blocks - out['covered_one']) / blocks:.2f}%); "
        f"by no fragment at all: {blocks - out['covered_any']} ({100 * (blocks - out['covered_any']) / blocks:.2f}%)"
    )
    return lines


def check_cds(root: Path, chrm: str, blocks, genes, genome) -> list[str]:
    """Compare the Human sequence of every cds file with the coding pieces cut out of the genome."""
    by_id = {gene.stable_id: gene for gene in genes}
    files = sorted(raw_dir(root, "cds", chrm).glob("*.fa"))
    equal, different, unknown_gene = [], [], []
    for path in files:
        gene = by_id.get(path.stem)
        records = human_records(path)
        if gene is None or len(records) != 1:
            unknown_gene.append(path.stem)
            continue
        pieces = b"".join(genome[start:stop].tobytes() for start, stop in merge(gene.cds))
        if gene.strand == -1:
            pieces = pieces.translate(COMPLEMENT)[::-1]
        in_file = records[0][1].replace(b"-", b"")
        if pieces == in_file:
            equal.append(path.stem)
        else:
            same = sum(a == b for a, b in zip(pieces, in_file))
            different.append(f"{path.stem} (genome {len(pieces)} bases, file {len(in_file)}, "
                             f"{same} equal from the start)")
    with_file = [by_id[name] for name in equal + [d.split()[0] for d in different]]
    coding = [gene for gene in genes if gene.cds]
    without = [gene for gene in coding if gene.stable_id not in {g.stable_id for g in with_file}]
    cds_blocks = merge((block.start, block.stop) for block in blocks["cds"])
    from_files = merge(interval for gene in with_file for interval in gene.cds)
    gained = total(subtract(cds_blocks, from_files))
    lines = [
        f"cds chromosome {chrm}: {len(files)} files; Human sequence equal to the genome pieces in {len(equal)}, "
        f"different in {len(different)}, gene not on this chromosome's protein-coding list in {len(unknown_gene)}",
    ]
    lines += [f"  different: {entry}" for entry in different]
    lines += [f"  not found: {name}" for name in unknown_gene]
    lines.append(
        f"  protein-coding genes with a canonical CDS: {len(coding)}; without a file: {len(without)} "
        f"({sum(total(merge(g.cds)) for g in without)} coding bases, summed over genes)"
    )
    lines.append(
        f"  cds blocks: {total(cds_blocks)} bases; in no gene that has a file: {gained} "
        f"({100 * gained / total(cds_blocks):.2f}%)"
    )
    return lines


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--chrm", action="append", help="chromosome; repeat for several (default: 21 and 22)")
    parser.add_argument("--region", action="append", choices=["cds", *NONCDS], help="default: every region")
    parser.add_argument("--data-root", default=None, help="alignment download root (default: DATA_HUMCHIMPORANGOR114)")
    parser.add_argument("--list", default=None, help="write the unmasked stretches outside their region's blocks to this tsv")
    args = parser.parse_args(argv)

    root = data_root(args.data_root)
    regions = args.region or ["cds", *NONCDS]
    list_out = open(args.list, "w") if args.list else None
    if list_out:
        list_out.write("\t".join(LIST_HEADER) + "\n")
    try:
        for chrm in args.chrm or ["21", "22"]:
            blocks, genes, genome, focal = load_chromosome(root, chrm)
            labels = label_positions(blocks, len(genome))
            for region in regions:
                if region == "cds":
                    lines = check_cds(root, chrm, blocks, genes, genome)
                else:
                    lines = report_region(region, chrm, check_region(root, region, chrm, labels, genome, genes, focal, list_out), root)
                print("\n".join(lines), flush=True)
    finally:
        if list_out:
            list_out.close()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
