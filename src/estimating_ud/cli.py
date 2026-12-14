"""Command-line interface: ``ud <stage> --chrm <chr> [--submodel singlent|trinuc]``.

Each command only parses options and calls the matching ``run`` function in
:mod:`estimating_ud.stages`. The stage modules are imported lazily so that ``ud --help``
does not pay for importing cogent3.
"""

from __future__ import annotations

from pathlib import Path

import click

from estimating_ud.config import DATA_ENV, RESULTS_ENV, results_dir
from estimating_ud.regions import (
    CHROMOSOMES,
    CHROMOSOMES_NO_Y,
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
        help=f"Results folder; the tables are in its tables/ sub-folder. Defaults to <repo>/results or ${RESULTS_ENV}.",
    )(f)


SITES_CHOICES = ("wholegenome", "sitesin_trinucmodel")  # estimating_ud.stages.mutability.SITES, without importing pandas


def sites_option(f):
    return click.option(
        "--sites",
        default="wholegenome",
        show_default=True,
        type=click.Choice(SITES_CHOICES),
        help="Positions the trinucleotides were counted on: the whole genome (ud human-triplets, tables "
        "*_UTwholegenome.csv) or the sites in the trinucleotide model (ud triplets-sitesin-trinucmodel, "
        "tables *_sitesin_trinucmodel.csv).",
    )(f)


def tables_dir_of(results) -> Path:
    return (Path(results) / "tables") if results else results_dir("tables")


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
    from estimating_ud.stages import align_cds as stage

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


@main.command("filter-noncds")
@chrm_option
@submodel_option
@region_option(NONCDS_REGIONS)
@data_root_option
def filter_noncds(chrm, submodel, regions, data_root):
    """Stage 3: filter every non-cds region (intergenic classes, intronsAR, utr5, utr3, introns)."""
    from estimating_ud.stages import filter_noncds as stage

    for path in stage.run(chrm, submodel, data_root, selected(regions, NONCDS_REGIONS)):
        click.echo(path)


@main.command("human-seq")
@chrm_option
@region_option(REGIONS)
@data_root_option
def human_seq(chrm, regions, data_root):
    """Concatenate the Human sequence of all nine regions (writes human_seq.fa)."""
    from estimating_ud.stages import human_seq as stage

    for path in stage.run(chrm, data_root, selected(regions, REGIONS)):
        click.echo(path)


@main.command("human-triplets")
@chrm_option
@data_root_option
def human_triplets(chrm, data_root):
    """Count the trinucleotides of every region on the Human genome (writes human_triplets/chrm<chr>.csv)."""
    from estimating_ud.stages import human_triplets as stage

    click.echo(stage.run(chrm, data_root))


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
    "sample lists a CpG, as the mean_cpgwindows table (with min_reads), and no per-sample table.",
)
@data_root_option
def methylation_windows(chrm, windows, cpg_windows_only, data_root):
    """Weighted average sperm CpG methylation per genomic window: per sample, and the plain mean of the samples.

    Reads <data root>/GSE222340_RAW.tar (docs/methylation_data.md) and writes three tables to
    <data root>/methylation_coordinates/. Positions are those of the files, not GRCh38.
    """
    from estimating_ud.stages import methylation_windows as stage

    paths = stage.run(chrm, data_root, window=windows, report=click.echo, cpg_windows_only=cpg_windows_only)
    for path in paths:
        click.echo(path)


@main.command("triplets-sitesin-trinucmodel")
@chrm_option
@data_root_option
def triplets_sitesin_trinucmodel(chrm, data_root):
    """Trinucleotide counts on the blocks of the filtered alignments, the eight regions with a constraint.

    Reads the raw fragments again and stops, writing nothing, unless their blocks are exactly
    trinucleotide_filtered.fa. Writes <data root>/human_triplets_sitesin_trinucmodel/chrm<chr>.csv.
    """
    from estimating_ud.stages import triplets_sitesin_trinucmodel as stage

    click.echo(stage.run(chrm, data_root, report=click.echo))


@main.command("fit")
@chrm_option
@submodel_option
@region_option(REGIONS)
@data_root_option
def fit(chrm, submodel, regions, data_root):
    """Stage 4: fit the substitution model of every region and pickle the result."""
    from estimating_ud.stages import fit as stage

    for path in stage.run(chrm, submodel, data_root, selected(regions, REGIONS)):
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
    "alignment written by ud quality fit-spscore (quality; trinuc only).",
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
@results_option
def constraint(data_root, submodels, chromosomes, neutral, window, threshold, results):
    """Stage 5: ENS, constraint and mean/SEM tables for every region (writes results/tables/*.csv).

    The mean/SEM table averages chromosomes 1-22 with a negative constraint counted as 0, as ud uobs does.
    """
    if neutral == "main" and (window is not None or threshold is not None):
        raise click.UsageError("--window and --threshold select the fit of --neutral quality; they mean nothing with --neutral main")
    if neutral == "quality" and "singlent" in submodels:
        raise click.UsageError("--neutral quality exists for --submodel trinuc only")
    from estimating_ud.stages import constraint as stage

    window = QUALITY_WINDOW if window is None else window
    threshold = QUALITY_THRESHOLD if threshold is None else threshold
    for path in stage.run(data_root, tables_dir_of(results), submodels, chromosomes, neutral, window, threshold):
        click.echo(path)


@main.command("mutability")
@data_root_option
@sites_option
@results_option
def mutability(data_root, sites, results):
    """Mutation rates, U_T and lengths per region from the trinucleotide count tables of --sites, chr 1-22."""
    from estimating_ud.stages import mutability as stage

    for path in stage.run(data_root, tables_dir_of(results), sites):
        click.echo(path)


@main.command("uobs")
@sites_option
@window_options
@results_option
def uobs(sites, window, threshold, results):
    """U_obs: constraint (ud constraint --neutral quality) x U_T (ud mutability --sites) per region and chromosome, chr 1-22."""
    import pandas as pd

    from estimating_ud.stages import uobs as stage

    paths = stage.run(tables_dir_of(results), sites, window, threshold)
    for path in paths:
        click.echo(path)
    click.echo(f"U_obs: {float(pd.read_csv(stage.table_paths(tables_dir_of(results), sites)['summary'])['Uobs'].iloc[0])!r}")


@main.command("compare-sites")
@results_option
def compare_sites(results):
    """Length, mutation rate, U_T and U_obs per region for both --sites, side by side (after ud uobs for both)."""
    from estimating_ud.stages import uobs as stage

    click.echo(stage.run_comparison(tables_dir_of(results)))


@main.group()
def quality():
    """Alignment-quality branch: repeat-masked and sp_score-filtered intergenicAR."""


@quality.command("masked-databank")
@chrm_option
@data_root_option
def masked_databank(chrm, data_root):
    """Write one renamed, gap-filtered file per fragment to <region>/nonmasked_alldata_chrm<chr>."""
    from estimating_ud.stages import quality as stage

    for path in stage.masked_databank(chrm, data_root):
        click.echo(path)


@quality.command("masked-concat")
@chrm_option
@data_root_option
def masked_concat(chrm, data_root):
    """Concatenate the gap-filtered fragments into <region>/chrm<chr>/singlent_nomasked.fa."""
    from estimating_ud.stages import quality as stage

    for path in stage.masked_concat(chrm, data_root):
        click.echo(path)


@quality.command("filter-spscore")
@chrm_option
@data_root_option
@window_options
def filter_spscore(chrm, data_root, window, threshold):
    """Keep the windows whose sp_score beats the threshold alignment; concatenate them."""
    from estimating_ud.stages import quality as stage

    for path in stage.filter_spscore(chrm, data_root, window, threshold):
        click.echo(path)


@quality.command("fit-spscore")
@chrm_option
@data_root_option
@window_options
def fit_spscore(chrm, data_root, window, threshold):
    """Fit GT_CpG_ss to the sp_score-filtered alignment and pickle the result."""
    from estimating_ud.stages import quality as stage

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
    """ENS of every fit-spscore pickle (writes results/tables/trinuc_ENS_spscore_*.csv)."""
    from estimating_ud.stages import quality as stage

    click.echo(stage.write_ens_spscore(data_root, tables_dir_of(results), window, threshold, chromosomes))
