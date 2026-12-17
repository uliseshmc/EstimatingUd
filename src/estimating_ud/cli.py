"""Command-line interface: ``ud <stage> --chrm <chr> [--submodel singlent|trinuc]``.

Each command only parses options and calls the matching ``run`` function: in
:mod:`estimating_ud.by_chromosome` for the stages of the analysis by chromosome, in
:mod:`estimating_ud.deSenaMethylation` for the methylation tables and in :mod:`estimating_ud.stages`
for the BED files of the regions. The stage
modules are imported lazily so that ``ud --help`` does not pay for importing pandas.
"""

from __future__ import annotations

from pathlib import Path

import click

from estimating_ud.config import (
    BY_CHROMOSOME,
    DATA_ENV,
    DESENA_METHYLATION,
    RESULTS_ENV,
    by_chromosome_results_dir,
    desena_methylation_results_dir,
    results_dir,
)
from estimating_ud.regions import (
    CHROMOSOMES,
    CHROMOSOMES_NO_Y,
    GAP_FLANK,
    METHYLATION_SITE_SAMPLES,
    NONCDS_REGIONS,
    QUALITY_THRESHOLD,
    QUALITY_WINDOW,
    REGIONS,
    SUBMODELS,
)


def chrm_option(f):
    # "-chrm" is kept as an alias so the pre-restructure docs and wrappers stay valid
    return click.option(
        "-chrm", "--chrm", "chrm", required=True, type=click.Choice(CHROMOSOMES), help="Chromosome to process."
    )(f)


def submodel_option(f):
    return click.option(
        "-submodel",
        "--submodel",
        "submodel",
        required=True,
        type=click.Choice(SUBMODELS),
        help="Substitution model family: singlent (motif length 1) or trinuc (motif length 3).",
    )(f)


def region_option(choices):
    """``--region`` (repeatable): limit a stage to some of ``choices``; every one of them when omitted."""

    def decorator(f):
        return click.option(
            "--region",
            "regions",
            multiple=True,
            type=click.Choice(choices),
            help=f"Region(s) to process; repeatable. Default: all ({', '.join(choices)}).",
        )(f)

    return decorator


def selected(regions, choices):
    """The regions given on the command line, once each and in the order given; all ``choices`` if none."""
    return tuple(dict.fromkeys(regions)) or tuple(choices)


def data_root_option(f):
    return click.option(
        "--data-root",
        "data_root",
        envvar=DATA_ENV,
        required=True,
        type=click.Path(file_okay=False, exists=True, path_type=Path),
        help=f"Alignment download root. Defaults to ${DATA_ENV}.",
    )(f)


def gap_flank_option(f):
    return click.option(
        "--gap-flank",
        "gap_flank",
        default=GAP_FLANK,
        show_default=True,
        type=click.IntRange(min=0),
        help="Alignment columns stage 3 removes on each side of every gap of a non-cds fragment. It names the "
        "files read and written (_gapflank_<x>bpomitted); cds has no flank.",
    )(f)


def window_options(f):
    f = click.option(
        "--window", default=QUALITY_WINDOW, show_default=True, type=int, help="Window size in alignment columns."
    )(f)
    return click.option(
        "--threshold",
        default=QUALITY_THRESHOLD,
        show_default=True,
        type=float,
        help="Fraction of one species' window that must be non-gap for the threshold alignment.",
    )(f)


def results_option(f):
    return click.option(
        "--results-dir",
        "results",
        type=click.Path(file_okay=False, path_type=Path),
        default=None,
        help=f"Results folder; the tables are in its tables/ sub-folder, those of the analysis by chromosome in "
        f"tables/{BY_CHROMOSOME}/. Defaults to <repo>/results or ${RESULTS_ENV}.",
    )(f)


SITES_CHOICES = ("wholegenome", "sitesin_trinucmodel")  # estimating_ud.by_chromosome.mutability.SITES, without importing pandas


def sites_option(f):
    return click.option(
        "--sites",
        default="wholegenome",
        show_default=True,
        type=click.Choice(SITES_CHOICES),
        help="Positions the trinucleotides were counted on: the whole genome (ud human-triplets, tables "
        "*_UTwholegenome.csv) or the sites in the trinucleotide model (ud triplets-sitesin-trinucmodel, "
        "tables *_sitesin_trinucmodel_gapflank_<x>bpomitted.csv).",
    )(f)


def tables_dir_of(results) -> Path:
    return (Path(results) / "tables") if results else results_dir("tables")


def by_chromosome_tables_dir_of(results) -> Path:
    """Where the stages of the analysis by chromosome write their tables: ``<results>/tables/by_chromosome``."""
    return (Path(results) / "tables" / BY_CHROMOSOME) if results else by_chromosome_results_dir("tables")


def desena_methylation_tables_dir_of(results) -> Path:
    """Where the methylation stages write their tables of results: ``<results>/tables/deSenaMethylation``."""
    return (Path(results) / "tables" / DESENA_METHYLATION) if results else desena_methylation_results_dir("tables")


@click.group()
@click.version_option(package_name="estimating-ud")
def main():
    """Estimate Ud from Human/Chimpanzee/Orangutan alignments, one stage at a time."""


@main.command("align-cds")
@chrm_option
@submodel_option
@data_root_option
def align_cds(chrm, submodel, data_root):
    """Stage 1: codon-align cds homologs, trim stops, drop degenerate motifs."""
    from estimating_ud.by_chromosome import align_cds as stage

    click.echo(stage.run(chrm, submodel, data_root))


@main.command("genic-coords")
@data_root_option
@click.option(
    "--chrm",
    "chromosomes",
    multiple=True,
    type=click.Choice(CHROMOSOMES),
    default=CHROMOSOMES,
    help="Chromosome(s) to write; repeatable. Default: 1-22, X and Y.",
)
@click.option(
    "--outdir",
    type=click.Path(file_okay=False, path_type=Path),
    default=None,
    help="Where to write the tables. Defaults to <data root>/genic_coordinates.",
)
def genic_coords(data_root, chromosomes, outdir):
    """Write the utr5, utr3 and merged gene span tables read by eti alignments --ref_coords."""
    from estimating_ud import genic_coords as stage

    for path in stage.run(data_root, chromosomes, outdir):
        click.echo(path)


@main.command("intergenic-coords")
@data_root_option
@click.option(
    "--chrm",
    "chromosomes",
    multiple=True,
    type=click.Choice(CHROMOSOMES),
    default=CHROMOSOMES,
    help="Chromosome(s) to write; repeatable. Default: 1-22, X and Y.",
)
@click.option(
    "--outdir",
    type=click.Path(file_okay=False, path_type=Path),
    default=None,
    help="Where to write the tables. Defaults to <data root>/intergenic_coordinates, replacing the tables there.",
)
@click.option(
    "--proximal-distance",
    type=click.IntRange(min=0),
    default=3000,
    show_default=True,
    help="Bases next to a protein-coding gene that count as proximal.",
)
def intergenic_coords(data_root, chromosomes, outdir, proximal_distance):
    """Write the gene, intergenic, proximal 5', proximal 3' and distal tables read by eti alignments --ref_coords."""
    from estimating_ud import intergenic_coords as stage

    for path in stage.run(data_root, chromosomes, outdir, proximal_distance=proximal_distance):
        click.echo(path)


@main.command("rna-coords")
@data_root_option
@click.option(
    "--chrm",
    "chromosomes",
    multiple=True,
    type=click.Choice(CHROMOSOMES),
    default=CHROMOSOMES,
    help="Chromosome(s) to write; repeatable. Default: 1-22, X and Y.",
)
@click.option(
    "--outdir",
    type=click.Path(file_okay=False, path_type=Path),
    default=None,
    help="Where to write the tables. Defaults to <data root>/rna_coordinates.",
)
def rna_coords(data_root, chromosomes, outdir):
    """Write the intergenic RNA tables read by eti alignments --ref_coords (after intergenic-coords)."""
    from estimating_ud import rna_coords as stage

    for path in stage.run(data_root, chromosomes, outdir, report=lambda line: click.echo(line, err=True)):
        click.echo(path)


@main.command("filter-noncds")
@chrm_option
@submodel_option
@region_option(NONCDS_REGIONS)
@gap_flank_option
@data_root_option
def filter_noncds(chrm, submodel, regions, gap_flank, data_root):
    """Stage 3: filter every non-cds region (intergenic classes, intronsAR, utr5, utr3, introns, intergenic_RNA).

    Nothing is kept within --gap-flank columns of a gap; the rest is filtered with omit_degenerates.
    Writes the alignment, its length and the table of its kept stretches on the genome.
    """
    from estimating_ud.by_chromosome import filter_noncds as stage

    for path in stage.run(chrm, submodel, data_root, selected(regions, NONCDS_REGIONS), flank=gap_flank, report=click.echo):
        click.echo(path)


@main.command("human-triplets")
@chrm_option
@data_root_option
def human_triplets(chrm, data_root):
    """Count the trinucleotides of every region on the Human genome (writes human_triplets/chrm<chr>.csv)."""
    from estimating_ud.by_chromosome import human_triplets as stage

    click.echo(stage.run(chrm, data_root))


@main.command("regions-bed")
@click.option(
    "--chrm",
    "chromosomes",
    multiple=True,
    type=click.Choice(CHROMOSOMES),
    help="For a trial: only these chromosomes; repeatable, and needs --out-dir. Default: 1-22, X and Y.",
)
@click.option(
    "--out-dir",
    type=click.Path(file_okay=False, path_type=Path),
    default=None,
    help="For a trial: write the files to this folder, not to the data store.",
)
@data_root_option
def regions_bed(chromosomes, out_dir, data_root):
    """Where every genomic region lies on the Human genome, one BED file per region.

    The eleven regions of triplet_coords (the positions left unmasked when each region was extracted,
    and other), without the stretches of N: the bases ud human-triplets counts. Three columns, no
    header: chromosome (22, not chr22), start and stop, 0-based and half-open; no strand, and rows
    that touch are one row. Writes <data root>/annotations_coordinates/genomic_regions/<region>.bed,
    replacing what is there, and only if every chromosome agrees with its table of ud human-triplets.
    """
    from estimating_ud.stages import regions_bed as stage

    for path in stage.run(data_root, chromosomes=chromosomes or None, out_dir=out_dir, report=click.echo):
        click.echo(path)


@main.command("methylation-windows")
@chrm_option
@click.option(
    "--window",
    "windows",
    multiple=True,
    default=(10_000,),
    show_default=True,
    type=click.IntRange(min=1),
    help="Window size in bp; repeatable, the archive is read once for all of them.",
)
@click.option(
    "--cpg-windows-only",
    is_flag=True,
    help="For small windows, and --window 1 for the individual CpG sites: write only the windows where a "
    "sample lists a CpG, as the mean_cpgwindows table (with min_reads), and no per-sample table. With "
    "--window 1 the value of a group is the mean of its samples that have reads at the site.",
)
@data_root_option
def methylation_windows(chrm, windows, cpg_windows_only, data_root):
    """Weighted average sperm CpG methylation per genomic window: per sample, and the plain mean of the samples.

    Reads <data root>/methylation_coordinates/GSE222340_RAW.tar (docs/deSenaMethylation/methylation_data.md) and writes
    three tables to <data root>/methylation_coordinates/intermediate_files/bychromosome/. Positions are those of the
    files, not GRCh38.
    """
    from estimating_ud.deSenaMethylation import methylation_windows as stage

    paths = stage.run(chrm, data_root, window=windows, report=click.echo, cpg_windows_only=cpg_windows_only)
    for path in paths:
        click.echo(path)


@main.command("methylation-cpg-sites")
@data_root_option
def methylation_cpg_sites(data_root):
    """Every CpG site of chromosomes 1-22, X and Y in one table per group of samples: all 20 (ab), a and b.

    Needs ud methylation-windows --window 1 --cpg-windows-only for every chromosome. Writes
    <data root>/methylation_coordinates/intermediate_files/methylation_CpGsites_{ab,a,b}_CHM13.csv: chromosome, position
    (T2T-CHM13), samples_with_reads, min_reads, reads and methylation, the mean of the samples of the
    group that have reads at the site.
    """
    from estimating_ud.deSenaMethylation import methylation_windows as stage

    for path in stage.write_cpg_sites(data_root, report=click.echo):
        click.echo(path)


@main.command("methylation-liftover")
@data_root_option
@results_option
def methylation_liftover(data_root, results):
    """The CpG sites of methylation_CpGsites_{ab,a,b}_CHM13.csv on GRCh38, with liftOver and the T2T chain file.

    Reads <data root>/methylation_coordinates/liftover_data/{liftOver,chm13v2-grch38.chain}. Keeps a
    site if it lands on chromosomes 1-22, X or Y as two adjacent bases that are CG in the installed
    GRCh38, and no other site is lifted onto either base. The three tables list the same sites, which
    are lifted once. Writes methylation_CpGsites_{ab,a,b}_GRCh38.csv beside the CHM13 tables, the
    unmapped and the dropped sites in liftover_data/, and methylation_liftover_summary.csv in
    results/tables/deSenaMethylation/. Stops, writing nothing, if fewer than 90% of the lifted sites are CG.
    """
    from estimating_ud.deSenaMethylation import methylation_liftover as stage

    for path in stage.run(data_root, desena_methylation_tables_dir_of(results), report=click.echo):
        click.echo(path)


@main.command("methylation-cpg-regions")
@click.option(
    "--samples",
    type=click.Choice(list(METHYLATION_SITE_SAMPLES)),
    default="a",
    show_default=True,
    help="The methylation table to read: all 20 samples (ab), time point a or time point b.",
)
@click.option(
    "--chrm",
    "chromosomes",
    multiple=True,
    type=click.Choice(CHROMOSOMES),
    help="For a trial: only these chromosomes; repeatable, and needs --out-dir. Default: 1-22, X and Y.",
)
@click.option(
    "--out-dir",
    type=click.Path(file_okay=False, path_type=Path),
    default=None,
    help="For a trial: write the table and its summary to this folder, not to the data store.",
)
@data_root_option
def methylation_cpg_regions(samples, chromosomes, out_dir, data_root):
    """Every CpG of the installed GRCh38 genome with its genomic region and its sperm methylation.

    One row per CG of the plus strand of chromosomes 1-22, X and Y: the 0-based position of the C, the
    region of the C and of the G (the eleven regions of triplet_coords), and samples_with_reads,
    min_reads, reads and methylation of methylation_CpGsites_<samples>_GRCh38.csv, empty for a CpG that
    table does not list. Writes <data root>/methylation_coordinates/CpGs_GRCh38_regions_methylation_<samples>.csv
    and, beside it, <the same name>_summary.csv: the CpGs counted per chromosome and region. Stops,
    writing nothing, if a site of the methylation table is not CG in the genome.
    """
    from estimating_ud.deSenaMethylation import methylation_cpg_regions as stage

    paths = stage.run(data_root, samples=samples, chromosomes=chromosomes or None, report=click.echo, out_dir=out_dir)
    for path in paths:
        click.echo(path)


@main.command("methylation-pooled-reads")
@click.option(
    "--samples",
    type=click.Choice(list(METHYLATION_SITE_SAMPLES)),
    default="a",
    show_default=True,
    help="The group of samples: all 20 (ab), time point a or time point b.",
)
@click.option(
    "--chrm",
    "chromosomes",
    multiple=True,
    type=click.Choice(CHROMOSOMES),
    help="For a trial: only the sites of these GRCh38 chromosomes; repeatable, and needs --out-dir.",
)
@click.option(
    "--out-dir",
    type=click.Path(file_okay=False, path_type=Path),
    default=None,
    help="For a trial: write the table to this folder, not to the data store.",
)
@data_root_option
def methylation_pooled_reads(samples, chromosomes, out_dir, data_root):
    """Methylated reads and reads of every CpG site on GRCh38, added over the samples of a group.

    Reads the sample files of <data root>/methylation_coordinates/GSE222340_RAW.tar again and places
    each site on GRCh38 with methylation_CpGsites_<samples>_GRCh38.csv. Writes
    methylation_CpGsites_<samples>_GRCh38_pooledreads.csv beside it: chromosome, position,
    methylated_reads, reads. Stops, writing nothing, unless the reads equal those of that table at
    every site.
    """
    from estimating_ud.deSenaMethylation import methylation_pooled_reads as stage

    click.echo(stage.run(data_root, samples=samples, chromosomes=chromosomes or None, report=click.echo, out_dir=out_dir))


@main.command("methylation-grch38-windows")
@click.option(
    "--samples",
    type=click.Choice(list(METHYLATION_SITE_SAMPLES)),
    default="a",
    show_default=True,
    help="The tables to read: all 20 samples (ab), time point a or time point b.",
)
@click.option("--window", default=1000, show_default=True, type=click.IntRange(min=1), help="Window size in bases.")
@click.option(
    "--chrm",
    "chromosomes",
    multiple=True,
    type=click.Choice(CHROMOSOMES),
    help="For a trial: only these chromosomes; repeatable, and needs --out-dir.",
)
@click.option(
    "--pooled-reads",
    "pooled",
    type=click.Path(dir_okay=False, exists=True, path_type=Path),
    default=None,
    help="For a trial: the table of ud methylation-pooled-reads to read, in place of the one of the data store.",
)
@click.option(
    "--out-dir",
    type=click.Path(file_okay=False, path_type=Path),
    default=None,
    help="For a trial: write the table to this folder, not to the data store.",
)
@data_root_option
def methylation_grch38_windows(samples, window, chromosomes, pooled, out_dir, data_root):
    """Methylation of the CpGs of GRCh38 per genomic window: the mean of the CpGs, and methylated reads over reads.

    Reads the tables of ud methylation-cpg-regions and ud methylation-pooled-reads. A window is
    [start, stop), start a multiple of --window from 0 on each chromosome. methylation_mean_of_cpgs is
    the plain mean of the CpGs of the window that have a value; methylation_pooled_reads is
    methylated_reads / reads, every CpG and every sample of the window added up. Only windows that
    hold a CpG of the genome are written, to
    <data root>/methylation_coordinates/CpGs_GRCh38_methylation_<samples>_window<W>.csv.
    """
    from estimating_ud.deSenaMethylation import methylation_grch38_windows as stage

    path = stage.run(
        data_root, samples=samples, window=window, report=click.echo, out_dir=out_dir, chromosomes=chromosomes or None, pooled=pooled
    )
    click.echo(path)


@main.command("methylation-level-windows")
@click.option(
    "--samples",
    type=click.Choice(list(METHYLATION_SITE_SAMPLES)),
    default="a",
    show_default=True,
    help="The window table to read: all 20 samples (ab), time point a or time point b.",
)
@click.option("--window", default=1000, show_default=True, type=click.IntRange(min=1), help="Window size, in bases, of the window table to read.")
@click.option(
    "--threshold",
    default=0.5,
    show_default=True,
    type=click.FloatRange(min=0, max=1),
    help="Low is a methylation_pooled_reads below it, high above it; a window at it is in neither table.",
)
@click.option(
    "--out-dir",
    type=click.Path(file_okay=False, path_type=Path),
    default=None,
    help="For a trial: write the two tables to this folder, not to the data store.",
)
@data_root_option
def methylation_level_windows(samples, window, threshold, out_dir, data_root):
    """Stretches of GRCh38 of low and of high methylation: consecutive windows joined (chromosome, start, stop).

    Reads methylation_pooled_reads of the table of ud methylation-grch38-windows and writes
    <data root>/methylation_coordinates/CpGs_lowmethylation_<samples>_windows.csv (windows below
    --threshold) and CpGs_highmethylation_<samples>_windows.csv (above). Consecutive windows of one
    chromosome are one row. A window at the threshold, without a value or without a CpG is in
    neither and ends a stretch. Each file begins with lines from # that say the threshold and the
    table it was computed from. With another --window or --threshold the names end in
    _window<W>_threshold<T>.
    """
    from estimating_ud.deSenaMethylation import methylation_level_windows as stage

    for path in stage.run(data_root, samples=samples, window=window, threshold=threshold, report=click.echo, out_dir=out_dir).values():
        click.echo(path)


@main.command("triplets-sitesin-trinucmodel")
@chrm_option
@gap_flank_option
@data_root_option
def triplets_sitesin_trinucmodel(chrm, gap_flank, data_root):
    """Trinucleotide counts on the filtered trinucleotide alignments, the nine regions with a constraint.

    Every region but cds: reads the alignment of --gap-flank and its stretches table (stage 3) and
    stops, writing nothing, unless the stretches are the whole alignment and their Human bases are
    the genome at their coordinates. cds: aligns every gene again and stops unless the kept columns
    are trinucleotide_filtered.fa. Writes
    <data root>/human_triplets_sitesin_trinucmodel_gapflank_<x>bpomitted/chrm<chr>.csv.
    """
    from estimating_ud.by_chromosome import triplets_sitesin_trinucmodel as stage

    click.echo(stage.run(chrm, data_root, gap_flank, report=click.echo))


@main.command("fit")
@chrm_option
@submodel_option
@region_option(REGIONS)
@gap_flank_option
@data_root_option
def fit(chrm, submodel, regions, gap_flank, data_root):
    """Stage 4: fit the substitution model of every region and pickle the result."""
    from estimating_ud.by_chromosome import fit as stage

    for path in stage.run(chrm, submodel, data_root, selected(regions, REGIONS), flank=gap_flank):
        click.echo(path)


@main.command("constraint")
@data_root_option
@click.option(
    "--submodel",
    "submodels",
    multiple=True,
    type=click.Choice(SUBMODELS),
    help="Submodel(s) to summarise; repeatable. Default: both, or trinuc alone with --neutral quality.",
)
@click.option(
    "--chrm",
    "chromosomes",
    multiple=True,
    type=click.Choice(CHROMOSOMES_NO_Y),
    default=CHROMOSOMES_NO_Y,
    help="Chromosome(s) to include; repeatable. Default: 1-22 and X.",
)
@click.option(
    "--neutral",
    type=click.Choice(["main", "quality"]),
    default="main",
    show_default=True,
    help="Neutral intergenicAR fit: the stage 4 fit (main) or the fit of the sp_score-filtered "
    "alignment written by ud quality fit-spscore (quality; trinuc only; no longer used: the other "
    "regions are filtered with the gap flank and that alignment is not).",
)
@click.option(
    "--window", default=None, type=int, help=f"With --neutral quality: window of the fit. [default: {QUALITY_WINDOW}]"
)
@click.option(
    "--threshold",
    default=None,
    type=float,
    help=f"With --neutral quality: threshold of the fit. [default: {QUALITY_THRESHOLD}]",
)
@gap_flank_option
@results_option
def constraint(data_root, submodels, chromosomes, neutral, window, threshold, gap_flank, results):
    """Stage 5: ENS, constraint and mean/SEM tables for every region (writes results/tables/by_chromosome/*.csv).

    The mean/SEM table averages chromosomes 1-22 with a negative constraint counted as 0, as ud uobs does.
    """
    if neutral == "main" and (window is not None or threshold is not None):
        raise click.UsageError("--window and --threshold select the fit of --neutral quality; they mean nothing with --neutral main")
    if neutral == "quality" and "singlent" in submodels:
        raise click.UsageError("--neutral quality exists for --submodel trinuc only")
    from estimating_ud.by_chromosome import constraint as stage

    window = QUALITY_WINDOW if window is None else window
    threshold = QUALITY_THRESHOLD if threshold is None else threshold
    for path in stage.run(data_root, by_chromosome_tables_dir_of(results), submodels, chromosomes, neutral, window, threshold, flank=gap_flank):
        click.echo(path)


@main.command("mutability")
@data_root_option
@sites_option
@click.option(
    "--gap-flank",
    "gap_flank",
    default=None,
    type=click.IntRange(min=0),
    help="For --sites sitesin_trinucmodel only: the gap flank of stage 3 whose alignments the positions are those "
    f"of ({GAP_FLANK} if not given). It names the count tables read and the tables written "
    "(_gapflank_<x>bpomitted). The whole genome takes none: its positions do not depend on the filter.",
)
@results_option
def mutability(data_root, sites, gap_flank, results):
    """Mutation rates, U_T and lengths per region from the trinucleotide count tables of --sites, chr 1-22."""
    from estimating_ud.by_chromosome import mutability as stage

    if stage.depends_on_filter(sites):
        gap_flank = GAP_FLANK if gap_flank is None else gap_flank
    elif gap_flank is not None:
        msg = f"--gap-flank is for --sites sitesin_trinucmodel: the positions of --sites {sites} do not depend on the filter"
        raise click.UsageError(msg)
    for path in stage.run(data_root, by_chromosome_tables_dir_of(results), sites, gap_flank):
        click.echo(path)


@main.command("uobs")
@sites_option
@gap_flank_option
@results_option
def uobs(sites, gap_flank, results):
    """U_obs: constraint (ud constraint, the trinuc table of --gap-flank) x U_T (ud mutability --sites) per region and chromosome, chr 1-22.

    With --sites sitesin_trinucmodel the U_T read is the one counted on the alignments of the same --gap-flank.
    """
    import pandas as pd

    from estimating_ud.by_chromosome import uobs as stage

    paths = stage.run(by_chromosome_tables_dir_of(results), sites, gap_flank)
    for path in paths:
        click.echo(path)
    click.echo(f"U_obs: {float(pd.read_csv(stage.table_paths(by_chromosome_tables_dir_of(results), sites, gap_flank)['summary'])['Uobs'].iloc[0])!r}")


@main.command("compare-sites")
@gap_flank_option
@results_option
def compare_sites(gap_flank, results):
    """Length, mutation rate, U_T and U_obs per region for both --sites, side by side (after ud uobs --gap-flank for both)."""
    from estimating_ud.by_chromosome import uobs as stage

    click.echo(stage.run_comparison(by_chromosome_tables_dir_of(results), gap_flank))


@main.group()
def quality():
    """Alignment-quality branch: repeat-masked and sp_score-filtered intergenicAR."""


@quality.command("masked-databank")
@chrm_option
@data_root_option
def masked_databank(chrm, data_root):
    """Write one renamed, gap-filtered file per fragment to <region>/nonmasked_alldata_chrm<chr>."""
    from estimating_ud.by_chromosome import quality as stage

    for path in stage.masked_databank(chrm, data_root):
        click.echo(path)


@quality.command("masked-concat")
@chrm_option
@data_root_option
def masked_concat(chrm, data_root):
    """Concatenate the gap-filtered fragments into <region>/chrm<chr>/singlent_nomasked.fa."""
    from estimating_ud.by_chromosome import quality as stage

    for path in stage.masked_concat(chrm, data_root):
        click.echo(path)


@quality.command("filter-spscore")
@chrm_option
@data_root_option
@window_options
def filter_spscore(chrm, data_root, window, threshold):
    """Keep the windows whose sp_score beats the threshold alignment; concatenate them."""
    from estimating_ud.by_chromosome import quality as stage

    for path in stage.filter_spscore(chrm, data_root, window, threshold):
        click.echo(path)


@quality.command("fit-spscore")
@chrm_option
@data_root_option
@window_options
def fit_spscore(chrm, data_root, window, threshold):
    """Fit GT_CpG_ss to the sp_score-filtered alignment and pickle the result."""
    from estimating_ud.by_chromosome import quality as stage

    for path in stage.fit_spscore(chrm, data_root, window, threshold):
        click.echo(path)


@quality.command("ens-spscore")
@data_root_option
@window_options
@click.option(
    "--chrm",
    "chromosomes",
    multiple=True,
    type=click.Choice(CHROMOSOMES_NO_Y),
    default=CHROMOSOMES_NO_Y,
    help="Chromosome(s) to include; repeatable. Default: 1-22 and X.",
)
@results_option
def ens_spscore(data_root, window, threshold, chromosomes, results):
    """ENS of every fit-spscore pickle (writes results/tables/by_chromosome/trinuc_ENS_spscore_*.csv)."""
    from estimating_ud.by_chromosome import quality as stage

    click.echo(stage.write_ens_spscore(data_root, by_chromosome_tables_dir_of(results), window, threshold, chromosomes))
