"""Region, chromosome and submodel vocabularies plus the on-disk layout under the data root.

The data layout is unchanged from the script generation of the pipeline:

    <data_root>/<region>/alldata_chrm<chr>/            raw eti output, one .fa per gene / block
    <data_root>/<region>/chrm<chr>/<label>.fa          concatenated filtered alignment
    <data_root>/<region>/chrm<chr>/<label>_alnstat.txt "alignment length: N"
    <data_root>/<region>/chrm<chr>/human_seq.fa        concatenated Human sequence
    <data_root>/<region>/chrm<chr>/sm_output/<fit>_lh.pickle

The filtered alignments of the non-cds regions, and everything computed from them, carry the gap
flank of stage 3 at the end of the name, before the extension (:func:`gapflank_label`): with the
default flank of 6 columns,

    <data_root>/<region>/chrm<chr>/<label>_gapflank_6bpomitted.fa
    <data_root>/<region>/chrm<chr>/<label>_alnstat_gapflank_6bpomitted.txt
    <data_root>/<region>/chrm<chr>/<label>_stretches_gapflank_6bpomitted.csv   where the kept columns lie on the genome
    <data_root>/<region>/chrm<chr>/sm_output/<fit>_lh_gapflank_6bpomitted.pickle

cds is not filtered that way and keeps the names without the label. The non-cds files without the
label are those of the filter used until 2026-12-15; nothing writes them any more, and
``ud triplets-sitesin-trinucmodel`` still reads them (docs/todo.md).

    <data_root>/human_triplets/chrm<chr>.csv           trinucleotide counts per region, from the genome
    <data_root>/human_triplets_sitesin_trinucmodel/chrm<chr>.csv   the same counts on the blocks of the filtered alignments
    <data_root>/annotations_coordinates/genomic_regions/<region>.bed   where each of the eleven regions of triplet_coords
                                                       lies on the genome, every chromosome in one file (ud regions-bed)
    <data_root>/<region>/quality_aligned_chrm<chr>/    sp_score-filtered alignment and its fit (ud quality)
    <data_root>/methylation_coordinates/               sperm CpG methylation (docs/methylation_data.md). The folder itself holds
                                                       the final tables, the original archive, the summary and liftover_data/;
                                                       the tables computed on the way are in intermediate_files/
                                                       (user's decision, 2026-12-16)
    <data_root>/methylation_coordinates/GSE222340_RAW.tar   the original data, 20 samples
    <data_root>/methylation_coordinates/liftover_data/ chain file and liftOver program for T2T-CHM13 -> GRCh38
    <data_root>/methylation_coordinates/CpGs_GRCh38_regions_methylation_{ab,a,b}.csv  every CpG of the GRCh38 genome, its region
                                                       and the methylation of those samples (ud methylation-cpg-regions),
                                                       each with its counts per region in <name>_summary.csv
    <data_root>/methylation_coordinates/CpGs_GRCh38_methylation_{ab,a,b}_window<W>.csv  the methylation of those CpGs per window
                                                       of W bases: mean of the CpGs, and methylated reads over reads
                                                       (ud methylation-grch38-windows)
    <data_root>/methylation_coordinates/CpGs_{low,high}methylation_{ab,a,b}_windows.csv  the stretches of consecutive 1 kb windows
                                                       whose methylated reads over reads is below, or above, 0.5
                                                       (ud methylation-level-windows)
    <data_root>/methylation_coordinates/intermediate_files/methylation_CpGsites_{ab,a,b}_CHM13.csv   every CpG of every chromosome,
                                                       for all 20 samples and for those of each time point (ud methylation-cpg-sites)
    <data_root>/methylation_coordinates/intermediate_files/methylation_CpGsites_{ab,a,b}_GRCh38.csv  the same sites lifted to GRCh38
                                                       (ud methylation-liftover)
    <data_root>/methylation_coordinates/intermediate_files/methylation_CpGsites_{ab,a,b}_GRCh38_pooledreads.csv  methylated reads
                                                       and reads of the sites on GRCh38, added over the samples (ud methylation-pooled-reads)
    <data_root>/methylation_coordinates/intermediate_files/bychromosome/  the tables per chromosome and window (ud methylation-windows),
                                                       and the two files of the paper

``utr5``, ``utr3`` and ``introns`` are located by coordinates (``ud genic-coords``, see
:mod:`estimating_ud.genic_coords`) and extracted with ``eti alignments --ref_coords``, so their raw
fragments are named ``homo_sapiens-<chr>-<start>-<stop>[-<i>].fa``; so are those of ``intergenic_RNA``
(``ud rna-coords``). Until 2026-11 the folder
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
    # the RNA genes outside the protein-coding gene spans (rna_coords.py); a region of stages 3 to 5
    # since 2026-12-16 and of the whole-genome U_T since 2026-12-17; the U_T on the sites in the
    # trinucleotide model does not count it (docs/todo.md)
    "intergenic_RNA",
]
# regions whose location comes from the genic_coordinates tables (ud genic-coords)
GENIC_REGIONS = ["utr5", "utr3", "introns"]
# regions whose raw fragments must be named by coordinates: the three above, intronsAR, which is
# extracted from the merged gene spans (genes_merged table) with everything but the focal repeats masked,
# and intergenic_RNA, extracted from the tables of ud rna-coords
COORDINATE_NAMED_REGIONS = [*GENIC_REGIONS, "intronsAR", "intergenic_RNA"]
NONCDS_REGIONS = ["intergenicAR", "intronsAR", "distalIG", "proximal5IG", "proximal3IG", *GENIC_REGIONS, "intergenic_RNA"]
# every region whose constraint is measured against intergenicAR
CONSTRAINT_REGIONS = [r for r in REGIONS if r != "intergenicAR"]
NEUTRAL_REGION = "intergenicAR"
# stage 3 removes this many alignment columns on each side of every gap of a non-cds fragment
GAP_FLANK = 6
MASKED_REGIONS = ["intergenicAR", "intronsAR", "distalIG"]
QUALITY_REGIONS = ["intergenicAR"]
# sp_score window (columns, keep it a multiple of 3) and threshold fraction; the q2/q3 SLURM
# wrappers hard-code the same values
QUALITY_WINDOW = 60
QUALITY_THRESHOLD = 0.5

# Every region of CONSTRAINT_REGIONS, in the order of the x axis of the figures, and the name shown
# there. intergenicAR is the neutral reference and has no constraint, so it is not among them. These
# are the regions of the constraint figure (notebook 02) and the regions that get a U_T, across the
# whole genome and on the sites in the trinucleotide model alike (stages.mutability.Sites.ut_regions;
# the second counts intergenic_RNA since it reads the gap-flank alignments).
CONSTRAINT_REGION_LABELS = {
    "cds": "CDS",
    "introns": "Intron",
    "intronsAR": "Intronic AR",
    "utr3": "3' UTR",
    "utr5": "5' UTR",
    "proximal5IG": "Proximal 5' IG",
    "proximal3IG": "Proximal 3' IG",
    "distalIG": "Distal IG",
    "intergenic_RNA": "Intergenic RNA",
}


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


def check_flank(flank: int) -> int:
    if isinstance(flank, bool) or not isinstance(flank, int) or flank < 0:
        msg = f"the gap flank is a number of alignment columns, 0 or more, not {flank!r}"
        raise ValueError(msg)
    return flank


def gapflank_label(flank: int | None) -> str:
    """What a file name carries, before the extension, when it depends on the gap flank of stage 3.

    ``_gapflank_<x>bpomitted`` for a flank of ``x`` columns; nothing for ``None``, the files of the
    filter without a flank.
    """
    return "" if flank is None else f"_gapflank_{check_flank(flank)}bpomitted"


def region_flank(region: str, flank: int | None) -> int | None:
    """The flank the files of ``region`` are named with: none for cds, which stage 1 filters without one."""
    return None if region == "cds" else flank


def filtered_fasta(data_root: Path, region: str, chrm: str, submodel: str, flank: int | None = None) -> Path:
    """The filtered alignment. ``flank`` is the gap flank of stage 3; cds takes none, whatever is passed."""
    label = FILTERED_LABEL[check_submodel(submodel)] + gapflank_label(region_flank(region, flank))
    return region_dir(data_root, region, chrm) / f"{label}.fa"


def alnstat_path(data_root: Path, region: str, chrm: str, submodel: str, flank: int | None = None) -> Path:
    label = FILTERED_LABEL[check_submodel(submodel)] + "_alnstat" + gapflank_label(region_flank(region, flank))
    return region_dir(data_root, region, chrm) / f"{label}.txt"


def stretches_csv(data_root: Path, region: str, chrm: str, submodel: str, flank: int) -> Path:
    """Where the kept columns of a non-cds filtered alignment lie on the genome (stage 3 writes it)."""
    label = FILTERED_LABEL[check_submodel(submodel)] + "_stretches" + gapflank_label(check_flank(flank))
    return region_dir(data_root, region, chrm) / f"{label}.csv"


def human_seq_fasta(data_root: Path, region: str, chrm: str) -> Path:
    return region_dir(data_root, region, chrm) / "human_seq.fa"


def human_triplets_csv(data_root: Path, chrm: str) -> Path:
    """Trinucleotide counts of every region of one chromosome, counted on the Human genome (``ud human-triplets``)."""
    return Path(data_root) / "human_triplets" / f"chrm{chrm}.csv"


def human_triplets_sitesin_trinucmodel_csv(data_root: Path, chrm: str, flank: int | None) -> Path:
    """Trinucleotide counts of the regions of one chromosome that have a constraint, counted on the
    filtered alignments of gap flank ``flank`` (``ud triplets-sitesin-trinucmodel``).

    ``flank`` has no default: the folder carries its label. ``None`` names the folder of the tables
    of 2026-12-08 (eight regions, the filter without a flank), which nothing writes any more.
    """
    return Path(data_root) / f"human_triplets_sitesin_trinucmodel{gapflank_label(flank)}" / f"chrm{chrm}.csv"


def genomic_regions_bed_dir(data_root: Path) -> Path:
    """The BED files of where the eleven regions of ``triplet_coords`` lie on the Human genome (``ud regions-bed``)."""
    return Path(data_root) / "annotations_coordinates" / "genomic_regions"


def genomic_region_bed(data_root: Path, region: str) -> Path:
    """The positions of one region on every chromosome: chromosome, start, stop; no header."""
    return genomic_regions_bed_dir(data_root) / f"{region}.bed"


METHYLATION_ARCHIVE = "GSE222340_RAW.tar"
METHYLATION_TABLES = ("persample", "mean", "samples")
# written in their place by ``ud methylation-windows --cpg-windows-only``
METHYLATION_CPG_TABLES = ("mean_cpgwindows", "samples")


def methylation_archive(data_root: Path) -> Path:
    """The tar of the 20 sperm methylation samples of GEO series GSE222340 (docs/methylation_data.md)."""
    return methylation_dir(data_root) / METHYLATION_ARCHIVE


def methylation_dir(data_root: Path) -> Path:
    """The methylation folder: the final tables, the archive, ``liftover_data/`` and ``intermediate_files/``.

    The final tables are those of :func:`methylation_cpg_regions` (with its summary),
    :func:`methylation_grch38_windows` and :func:`methylation_level_windows`. The tables computed on
    the way to them are under :func:`methylation_intermediate_dir` (user's decision, 2026-12-16).
    """
    return Path(data_root) / "methylation_coordinates"


def methylation_intermediate_dir(data_root: Path) -> Path:
    """The tables computed on the way to the final ones: the site tables, their pooled reads, and ``bychromosome/``."""
    return methylation_dir(data_root) / "intermediate_files"


def methylation_bychromosome_dir(data_root: Path) -> Path:
    """The tables of ``ud methylation-windows``, one set per chromosome and window, and the paper's two files."""
    return methylation_intermediate_dir(data_root) / "bychromosome"


def methylation_paper_bed(data_root: Path) -> Path:
    """The paper's 100 kb track: the mean of the 20 samples per bin."""
    return methylation_bychromosome_dir(data_root) / "cpg_methylation_100kbp_bins_CHM13.bed"


def methylation_paper_sample_bins(data_root: Path) -> Path:
    """The paper's 10 kb table: one value per sample and bin."""
    return methylation_bychromosome_dir(data_root) / "sample_10kb_bins.txt"


# The tables of every CpG site, by the samples a value is the mean of: all 20 (time points a and b),
# the ten of time point a (younger) or the ten of b (older). The value is the name of their rows in
# the per-chromosome tables.
METHYLATION_SITE_SAMPLES = {"ab": "both", "a": "a", "b": "b"}


def _site_samples(samples: str) -> str:
    if samples not in METHYLATION_SITE_SAMPLES:
        msg = f"samples must be one of {', '.join(METHYLATION_SITE_SAMPLES)}, got {samples!r}"
        raise ValueError(msg)
    return samples


def methylation_cpg_sites(data_root: Path, samples: str) -> Path:
    """Every CpG site of every chromosome in one table (``ud methylation-cpg-sites``); positions on T2T-CHM13.

    ``samples`` is ``ab``, ``a`` or ``b``: the samples the values are the mean of.
    """
    return methylation_intermediate_dir(data_root) / f"methylation_CpGsites_{_site_samples(samples)}_CHM13.csv"


def methylation_cpg_sites_grch38(data_root: Path, samples: str) -> Path:
    """The CpG sites lifted to GRCh38 (``ud methylation-liftover``), beside the T2T-CHM13 table of the same samples."""
    return methylation_intermediate_dir(data_root) / f"methylation_CpGsites_{_site_samples(samples)}_GRCh38.csv"


def methylation_cpg_regions(data_root: Path, samples: str) -> Path:
    """Every CpG of the GRCh38 genome with its region and the methylation of ``samples`` (``ud methylation-cpg-regions``)."""
    return methylation_dir(data_root) / f"CpGs_GRCh38_regions_methylation_{_site_samples(samples)}.csv"


def methylation_cpg_regions_summary(data_root: Path, samples: str) -> Path:
    """The CpGs of :func:`methylation_cpg_regions` counted per chromosome and region, beside that table."""
    return methylation_dir(data_root) / f"CpGs_GRCh38_regions_methylation_{_site_samples(samples)}_summary.csv"


def methylation_grch38_windows(data_root: Path, samples: str, window: int) -> Path:
    """Mean methylation of the CpGs of :func:`methylation_cpg_regions` per window of ``window`` bases (``ud methylation-grch38-windows``)."""
    return methylation_dir(data_root) / f"CpGs_GRCh38_methylation_{_site_samples(samples)}_window{window}.csv"


def methylation_pooled_reads(data_root: Path, samples: str) -> Path:
    """Methylated reads and reads of every site of :func:`methylation_cpg_sites_grch38`, added over the samples (``ud methylation-pooled-reads``)."""
    return methylation_intermediate_dir(data_root) / f"methylation_CpGsites_{_site_samples(samples)}_GRCh38_pooledreads.csv"


# The window size and the threshold of the tables of ``ud methylation-level-windows`` that carry neither in their name.
METHYLATION_LEVEL_WINDOW = 1000
METHYLATION_LEVEL_THRESHOLD = 0.5


def methylation_level_windows(
    data_root: Path, level: str, samples: str, window: int = METHYLATION_LEVEL_WINDOW, threshold: float = METHYLATION_LEVEL_THRESHOLD
) -> Path:
    """The stretches of consecutive windows of low or of high methylation (``ud methylation-level-windows``).

    ``level`` is ``low`` or ``high``. The name says the window size and the threshold only when they
    are not 1 kb and 0.5, so that the tables of other values never replace those.
    """
    if level not in ("low", "high"):
        msg = f"level must be low or high, got {level!r}"
        raise ValueError(msg)
    name = f"CpGs_{level}methylation_{_site_samples(samples)}_windows"
    if window != METHYLATION_LEVEL_WINDOW or threshold != METHYLATION_LEVEL_THRESHOLD:
        name += f"_window{window}_threshold{threshold:g}"
    return methylation_dir(data_root) / f"{name}.csv"


def methylation_liftover_dir(data_root: Path) -> Path:
    """The user's ``liftOver`` program and chain file for T2T-CHM13 -> GRCh38."""
    return methylation_dir(data_root) / "liftover_data"


def methylation_liftover_program(data_root: Path) -> Path:
    return methylation_liftover_dir(data_root) / "liftOver"


def methylation_chain(data_root: Path) -> Path:
    """The T2T consortium's chain file from T2T-CHM13 v2.0 to GRCh38: one-to-one, same chromosome only."""
    return methylation_liftover_dir(data_root) / "chm13v2-grch38.chain"


def methylation_liftover_unmapped(data_root: Path) -> Path:
    """The CpG sites ``liftOver`` could not map, each under its reason (``ud methylation-liftover``).

    One file for the three tables: they list the same sites, and this one holds no value.
    """
    return methylation_liftover_dir(data_root) / "methylation_CpGsites_CHM13_unmapped.bed"


def methylation_liftover_dropped(data_root: Path, samples: str) -> Path:
    """The CpG sites ``liftOver`` mapped and a check dropped, with where they landed (``ud methylation-liftover``)."""
    return methylation_liftover_dir(data_root) / f"methylation_CpGsites_{_site_samples(samples)}_CHM13_dropped.csv"


def methylation_table(data_root: Path, chrm: str, window: int, table: str) -> Path:
    """One of the tables of ``ud methylation-windows``: ``persample``, ``mean`` or ``samples``.

    Or ``mean_cpgwindows``, the mean table of the windows that list a CpG (``--cpg-windows-only``).
    """
    known = (*METHYLATION_TABLES, *METHYLATION_CPG_TABLES)
    if table not in known:
        msg = f"table must be one of {tuple(dict.fromkeys(known))}, got {table!r}"
        raise ValueError(msg)
    return methylation_bychromosome_dir(data_root) / f"chrm{chrm}_window{window}_{table}.csv"


def read_alnstat(path: Path) -> int:
    """The length written by :func:`write_alnstat`."""
    text = Path(path).read_text().strip()
    prefix = "alignment length: "
    if not text.startswith(prefix) or not text[len(prefix):].isdigit():
        msg = f"{path} does not hold 'alignment length: <number>': {text!r}"
        raise ValueError(msg)
    return int(text[len(prefix):])


def fit_pickle(data_root: Path, region: str, chrm: str, submodel: str, flank: int | None = None) -> Path:
    """The fit of :func:`filtered_fasta` with the same ``flank``."""
    label = f"{FIT_LABEL[check_submodel(submodel)]}_lh" + gapflank_label(region_flank(region, flank))
    return region_dir(data_root, region, chrm) / "sm_output" / f"{label}.pickle"


def quality_dir(data_root: Path, region: str, chrm: str) -> Path:
    """Folder of the sp_score-filtered alignment of a region (``ud quality filter-spscore``)."""
    return Path(data_root) / region / f"quality_aligned_chrm{chrm}"


def quality_pickle(data_root: Path, region: str, chrm: str, window: int, threshold: float) -> Path:
    """Fit of the sp_score-filtered alignment (``ud quality fit-spscore``)."""
    return quality_dir(data_root, region, chrm) / "sm_output" / f"trinucleotide_lh_window{window}_qualitythreshold{threshold}.pickle"


def write_alnstat(path: Path, length: int) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(f"alignment length: {length}")
