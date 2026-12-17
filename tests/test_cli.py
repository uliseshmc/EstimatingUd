import importlib

import pytest
from click.testing import CliRunner

from estimating_ud.cli import main
from estimating_ud.regions import NONCDS_REGIONS, REGIONS

COMMANDS = [
    ["align-cds"], ["genic-coords"], ["intergenic-coords"], ["rna-coords"], ["filter-noncds"], ["human-triplets"], ["regions-bed"], ["triplets-sitesin-trinucmodel"], ["methylation-windows"], ["methylation-cpg-sites"], ["methylation-liftover"], ["methylation-cpg-regions"], ["methylation-pooled-reads"], ["methylation-grch38-windows"], ["methylation-level-windows"], ["fit"], ["constraint"],
    ["mutability"], ["uobs"], ["compare-sites"],
    ["quality"], ["quality", "masked-databank"], ["quality", "masked-concat"],
    ["quality", "filter-spscore"], ["quality", "fit-spscore"], ["quality", "ens-spscore"],
]


def test_help_of_every_command():
    runner = CliRunner()
    assert runner.invoke(main, ["--help"]).exit_code == 0
    for cmd in COMMANDS:
        result = runner.invoke(main, [*cmd, "--help"])
        assert result.exit_code == 0, (cmd, result.output)


def test_single_dash_aliases_accepted(data_root):
    result = CliRunner().invoke(main, ["filter-noncds", "-chrm", "22", "-submodel", "singlent", "--data-root", str(data_root)])
    # distalIG, intergenicAR and introns exist in the fixture, the other regions do not
    assert "does not exist" in str(result.exception) or result.exit_code == 0


def test_data_root_from_env(data_root, monkeypatch):
    monkeypatch.setenv("DATA_HUMCHIMPORANGOR114", str(data_root))
    result = CliRunner().invoke(main, ["filter-noncds", "--chrm", "22", "--submodel", "singlent", "--region", "intronsAR"])
    assert result.exit_code != 0  # the fixture has no intronsAR, but the env var was picked up
    assert "Missing option" not in result.output


@pytest.mark.parametrize(
    ("args", "message"),
    [
        (["--neutral", "quality", "--submodel", "singlent"], "trinuc only"),
        (["--neutral", "quality", "--submodel", "trinuc", "--submodel", "singlent"], "trinuc only"),
        (["--window", "60"], "--neutral quality"),  # --neutral main is the default
        (["--neutral", "main", "--threshold", "0.5"], "--neutral quality"),
    ],
)
def test_constraint_neutral_usage_errors(args, message, tmp_path):
    result = CliRunner().invoke(main, ["constraint", "--data-root", str(tmp_path), *args])
    assert result.exit_code == 2
    assert message in result.output


@pytest.mark.parametrize(
    ("args", "expected"),
    [
        ([], ((), "main", 60, 0.5)),
        (["--neutral", "quality"], ((), "quality", 60, 0.5)),
        (["--neutral", "quality", "--window", "30", "--threshold", "0.8"], ((), "quality", 30, 0.8)),
        (["--submodel", "trinuc"], (("trinuc",), "main", 60, 0.5)),
    ],
)
def test_constraint_passes_the_neutral_reference(args, expected, tmp_path, monkeypatch):
    stage = importlib.import_module("estimating_ud.by_chromosome.constraint")
    calls = []
    monkeypatch.setattr(stage, "run", lambda *a, **kwargs: calls.append((a, kwargs)) or [])
    result = CliRunner().invoke(main, ["constraint", "--data-root", str(tmp_path), "--results-dir", str(tmp_path), *args])
    assert result.exit_code == 0, result.output
    (data_root, tables_dir, submodels, chromosomes, neutral, window, threshold), kwargs = calls[-1]
    assert (submodels, neutral, window, threshold) == expected
    assert kwargs == {"flank": 6}  # the default gap flank
    assert tables_dir == tmp_path / "tables" / "by_chromosome" and len(chromosomes) == 23


def test_bad_chromosome_rejected():
    result = CliRunner().invoke(main, ["fit", "--chrm", "23", "--submodel", "trinuc", "--data-root", "."])
    assert result.exit_code == 2
    assert "Invalid value" in result.output


@pytest.mark.parametrize(
    ("command", "module", "extra", "all_regions"),
    [
        ("filter-noncds", "filter_noncds", ["--submodel", "trinuc"], NONCDS_REGIONS),
        ("fit", "fit", ["--submodel", "trinuc"], REGIONS),
    ],
)
def test_region_option_limits_a_stage(command, module, extra, all_regions, tmp_path, monkeypatch):
    stage = importlib.import_module(f"estimating_ud.by_chromosome.{module}")
    calls = []
    monkeypatch.setattr(stage, "run", lambda *args, **kwargs: calls.append(args) or [])
    runner = CliRunner()
    base = [command, "--chrm", "22", *extra, "--data-root", str(tmp_path)]

    result = runner.invoke(main, [*base, "--region", "utr5", "--region", "introns", "--region", "utr5"])
    assert result.exit_code == 0, result.output
    assert calls[-1][-1] == ("utr5", "introns")  # once each, in the order given

    result = runner.invoke(main, base)
    assert result.exit_code == 0, result.output
    assert calls[-1][-1] == tuple(all_regions)  # no --region: every region of the stage


@pytest.mark.parametrize(
    "args",
    [
        ["filter-noncds", "--chrm", "22", "--submodel", "trinuc", "--region", "cds"],  # cds is not a non-cds region
        ["fit", "--chrm", "22", "--submodel", "trinuc", "--region", "introns5UTR"],  # class retired in 2026-11
        ["fit", "--chrm", "22", "--submodel", "trinuc", "--region", "nonsense"],
    ],
)
def test_unknown_region_rejected(args, tmp_path):
    result = CliRunner().invoke(main, [*args, "--data-root", str(tmp_path)])
    assert result.exit_code == 2
    assert "Invalid value" in result.output


@pytest.mark.parametrize(
    ("command", "module", "extra"),
    [
        ("filter-noncds", "filter_noncds", ["--chrm", "22", "--submodel", "trinuc"]),
        ("fit", "fit", ["--chrm", "22", "--submodel", "trinuc"]),
        ("constraint", "constraint", []),
    ],
)
def test_gap_flank_option_reaches_the_stage(command, module, extra, tmp_path, monkeypatch):
    stage = importlib.import_module(f"estimating_ud.by_chromosome.{module}")
    calls = []
    monkeypatch.setattr(stage, "run", lambda *args, **kwargs: calls.append(kwargs) or [])
    runner = CliRunner()
    base = [command, *extra, "--data-root", str(tmp_path), *(["--results-dir", str(tmp_path)] if command == "constraint" else [])]

    assert runner.invoke(main, base).exit_code == 0
    assert calls[-1]["flank"] == 6  # the default
    assert runner.invoke(main, [*base, "--gap-flank", "10"]).exit_code == 0
    assert calls[-1]["flank"] == 10
    result = runner.invoke(main, [*base, "--gap-flank", "-1"])
    assert result.exit_code == 2 and "Invalid value" in result.output


def test_gap_flank_option_of_the_counts_on_the_filtered_alignments(tmp_path, monkeypatch):
    stage = importlib.import_module("estimating_ud.by_chromosome.triplets_sitesin_trinucmodel")
    calls = []
    monkeypatch.setattr(stage, "run", lambda chrm, data_root, flank, **kwargs: calls.append(flank) or "table")
    runner = CliRunner()
    base = ["triplets-sitesin-trinucmodel", "--chrm", "22", "--data-root", str(tmp_path)]
    assert runner.invoke(main, base).exit_code == 0 and calls[-1] == 6  # the default, that of stage 3
    assert runner.invoke(main, [*base, "--gap-flank", "10"]).exit_code == 0 and calls[-1] == 10
    result = runner.invoke(main, [*base, "--gap-flank", "-1"])
    assert result.exit_code == 2 and "Invalid value" in result.output


def test_gap_flank_option_of_mutability_is_for_the_sites_in_the_trinucleotide_model(tmp_path, monkeypatch):
    # the whole-genome U_T does not depend on the filter and takes no flank; the U_T on the sites in
    # the trinucleotide model is that of one flank, the default of stage 3 unless another is given
    stage = importlib.import_module("estimating_ud.by_chromosome.mutability")
    calls = []
    monkeypatch.setattr(stage, "run", lambda data_root, tables_dir, sites, flank: calls.append((sites, flank)) or [])
    runner = CliRunner()
    base = ["mutability", "--data-root", str(tmp_path), "--results-dir", str(tmp_path)]
    assert runner.invoke(main, base).exit_code == 0 and calls[-1] == ("wholegenome", None)
    model = [*base, "--sites", "sitesin_trinucmodel"]
    assert runner.invoke(main, model).exit_code == 0 and calls[-1] == ("sitesin_trinucmodel", 6)
    assert runner.invoke(main, [*model, "--gap-flank", "10"]).exit_code == 0 and calls[-1] == ("sitesin_trinucmodel", 10)
    result = runner.invoke(main, [*base, "--gap-flank", "6"])
    assert result.exit_code == 2 and "--gap-flank is for --sites sitesin_trinucmodel" in result.output
    assert len(calls) == 3
