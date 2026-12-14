"""Region, chromosome and submodel vocabularies plus the on-disk layout under the data root.

The data layout is unchanged from the script generation of the pipeline:

    <data_root>/<region>/alldata_chrm<chr>/            raw eti output, one .fa per gene / block
    <data_root>/<region>/chrm<chr>/<label>.fa          concatenated filtered alignment
    <data_root>/<region>/chrm<chr>/<label>_alnstat.txt "alignment length: N"
    <data_root>/<region>/chrm<chr>/human_seq.fa        concatenated Human sequence
    <data_root>/<region>/chrm<chr>/sm_output/<fit>_lh.pickle
    <data_root>/human_triplets/chrm<chr>.csv           trinucleotide counts per region, from the genome
    <data_root>/human_triplets_sitesin_trinucmodel/chrm<chr>.csv   the same counts on the blocks of the filtered alignments
    <data_root>/<region>/quality_aligned_chrm<chr>/    sp_score-filtered alignment and its fit (ud quality)
    <data_root>/GSE222340_RAW.tar                      sperm CpG methylation, 20 samples (docs/methylation_data.md)
    <data_root>/methylation_coordinates/               its tables per genomic window (ud methylation-windows)

``utr5``, ``utr3`` and ``introns`` are located by coordinates (``ud genic-coords``, see
:mod:`estimating_ud.genic_coords`) and extracted with ``eti alignments --ref_coords``, so their raw
fragments are named ``homo_sapiens-<chr>-<start>-<stop>[-<i>].fa``. Until 2026-11 the folder
``introns/alldata_chrm<chr>`` held one fragment per gene (``ENSG...fa``) from which three classes
were cut at the first and last masked position; :func:`check_coordinate_named` refuses that layout.

``intronsAR`` is extracted from the merged gene spans of the same tables since 2026-12 (before, one
fragment per gene, so a position in two overlapping genes was held twice); the per-gene layout is
refused for it too.
"""

from __future__ import annotations

import re
from pathlib import Path

CHROMOSOMES = [str(i) for i in range(1, 23)] + ["X", "Y"]
CHROMOSOMES_NO_Y = CHROMOSOMES[:-1]  # the constraint tables skip Y (no cds alignment)
AUTOSOMES = CHROMOSOMES[:22]  # U_T across the whole genome and U_obs also leave X out

SUBMODELS = ("singlent", "trinuc")
MOTIF_LENGTH = {"singlent": 1, "trinuc": 3}
# note: the trinuc label is "trinucleotide", not "trinuc", on disk
FILTERED_LABEL = {"singlent": "singlent_filtered", "trinuc": "trinucleotide_filtered"}
FIT_LABEL = {"singlent": "singlent", "trinuc": "trinucleotide"}
RESULTS_LABEL = {"singlent": "singlent", "trinuc": "trinuc"}

REGIONS = [
    "cds",
    "intronsAR",
    "utr3",
    "utr5",
    "introns",
    "intergenicAR",
    "distalIG",
    "proximal5IG",
    "proximal3IG",
]
# regions whose location comes from the genic_coordinates tables (ud genic-coords)
GENIC_REGIONS = ["utr5", "utr3", "introns"]
# regions whose raw fragments must be named by coordinates: the three above, and intronsAR, which is
# extracted from the merged gene spans (genes_merged table) with everything but the focal repeats masked
COORDINATE_NAMED_REGIONS = [*GENIC_REGIONS, "intronsAR"]
NONCDS_REGIONS = ["intergenicAR", "intronsAR", "distalIG", "proximal5IG", "proximal3IG", *GENIC_REGIONS]
# every region whose constraint is measured against intergenicAR
CONSTRAINT_REGIONS = [r for r in REGIONS if r != "intergenicAR"]
NEUTRAL_REGION = "intergenicAR"
MASKED_REGIONS = ["intergenicAR", "intronsAR", "distalIG"]
QUALITY_REGIONS = ["intergenicAR"]
# sp_score window (columns, keep it a multiple of 3) and threshold fraction; the q2/q3 SLURM
# wrappers hard-code the same values
QUALITY_WINDOW = 60
QUALITY_THRESHOLD = 0.5

# The eight regions of the figures, in the order of the x axis, and the names shown there.
# intergenicAR is the neutral reference and has no constraint, so it is not among them.
REGION_LABELS = {
    "cds": "CDS",
    "introns": "Intron",
    "intronsAR": "Intronic AR",
    "utr3": "3' UTR",
    "utr5": "5' UTR",
    "proximal5IG": "Proximal 5' IG",
    "proximal3IG": "Proximal 3' IG",
    "distalIG": "Distal IG",
}
FIGURE_REGIONS = list(REGION_LABELS)


def check_submodel(submodel: str) -> str:
    if submodel not in SUBMODELS:
        msg = f"Trying to use a substitution model other than {', '.join(SUBMODELS)}: {submodel!r}"
        raise ValueError(msg)
    return submodel


def raw_dir(data_root: Path, region: str, chrm: str) -> Path:
    """Directory of raw eti output for a region."""
    return Path(data_root) / region / f"alldata_chrm{chrm}"


_COORDINATE_NAMED = re.compile(r"^[A-Za-z_]+-[^-]+-\d+-\d+(-\d+)?$")


def check_coordinate_named(folder: Path, region: str) -> None:
    """Refuse a raw folder of a region extracted by coordinates that holds fragments named any other way.

    ``eti alignments --ref_coords`` names its output ``<species>-<chr>-<start>-<stop>[-<i>].fa``.
    A file such as ``ENSG00000100345.fa`` in ``introns/alldata_chrm<chr>`` is the earlier per-gene
    download, where coding sequence and repeats were masked but UTR exons were not. In
    ``intronsAR/alldata_chrm<chr>`` it is the per-gene download that held the positions of
    overlapping genes more than once.
    """
    if region not in COORDINATE_NAMED_REGIONS:
        return
    for path in sorted(Path(folder).glob("*.fa")):
        if not _COORDINATE_NAMED.match(path.stem):
            msg = (
                f"{folder} holds fragments that are not named by coordinates (for example {path.name}). "
                f"It looks like the per-gene download used before the {region!r} region was extracted by "
                f"coordinates; extract it again with scripts/download/{region}.sh before filtering."
            )
            raise ValueError(msg)


def region_dir(data_root: Path, region: str, chrm: str) -> Path:
    return Path(data_root) / region / f"chrm{chrm}"


def filtered_fasta(data_root: Path, region: str, chrm: str, submodel: str) -> Path:
    return region_dir(data_root, region, chrm) / f"{FILTERED_LABEL[check_submodel(submodel)]}.fa"


def alnstat_path(data_root: Path, region: str, chrm: str, submodel: str) -> Path:
    return region_dir(data_root, region, chrm) / f"{FILTERED_LABEL[check_submodel(submodel)]}_alnstat.txt"


def human_seq_fasta(data_root: Path, region: str, chrm: str) -> Path:
    return region_dir(data_root, region, chrm) / "human_seq.fa"


def human_triplets_csv(data_root: Path, chrm: str) -> Path:
    """Trinucleotide counts of every region of one chromosome, counted on the Human genome (``ud human-triplets``)."""
    return Path(data_root) / "human_triplets" / f"chrm{chrm}.csv"


def human_triplets_sitesin_trinucmodel_csv(data_root: Path, chrm: str) -> Path:
    """Trinucleotide counts of the eight regions of one chromosome, counted on the blocks of the filtered
    alignments (``ud triplets-sitesin-trinucmodel``)."""
    return Path(data_root) / "human_triplets_sitesin_trinucmodel" / f"chrm{chrm}.csv"


METHYLATION_ARCHIVE = "GSE222340_RAW.tar"
METHYLATION_TABLES = ("persample", "mean", "samples")
# written in their place by ``ud methylation-windows --cpg-windows-only``
METHYLATION_CPG_TABLES = ("mean_cpgwindows", "samples")


def methylation_archive(data_root: Path) -> Path:
    """The tar of the 20 sperm methylation samples of GEO series GSE222340 (docs/methylation_data.md)."""
    return Path(data_root) / METHYLATION_ARCHIVE


def methylation_dir(data_root: Path) -> Path:
    return Path(data_root) / "methylation_coordinates"


def methylation_table(data_root: Path, chrm: str, window: int, table: str) -> Path:
    """One of the tables of ``ud methylation-windows``: ``persample``, ``mean`` or ``samples``.

    Or ``mean_cpgwindows``, the mean table of the windows that list a CpG (``--cpg-windows-only``).
    """
    known = (*METHYLATION_TABLES, *METHYLATION_CPG_TABLES)
    if table not in known:
        msg = f"table must be one of {tuple(dict.fromkeys(known))}, got {table!r}"
        raise ValueError(msg)
    return methylation_dir(data_root) / f"chrm{chrm}_window{window}_{table}.csv"


def read_alnstat(path: Path) -> int:
    """The length written by :func:`write_alnstat`."""
    text = Path(path).read_text().strip()
    prefix = "alignment length: "
    if not text.startswith(prefix) or not text[len(prefix):].isdigit():
        msg = f"{path} does not hold 'alignment length: <number>': {text!r}"
        raise ValueError(msg)
    return int(text[len(prefix):])


def fit_pickle(data_root: Path, region: str, chrm: str, submodel: str) -> Path:
    return region_dir(data_root, region, chrm) / "sm_output" / f"{FIT_LABEL[check_submodel(submodel)]}_lh.pickle"


def quality_dir(data_root: Path, region: str, chrm: str) -> Path:
    """Folder of the sp_score-filtered alignment of a region (``ud quality filter-spscore``)."""
    return Path(data_root) / region / f"quality_aligned_chrm{chrm}"


def quality_pickle(data_root: Path, region: str, chrm: str, window: int, threshold: float) -> Path:
    """Fit of the sp_score-filtered alignment (``ud quality fit-spscore``)."""
    return quality_dir(data_root, region, chrm) / "sm_output" / f"trinucleotide_lh_window{window}_qualitythreshold{threshold}.pickle"


def write_alnstat(path: Path, length: int) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(f"alignment length: {length}")
