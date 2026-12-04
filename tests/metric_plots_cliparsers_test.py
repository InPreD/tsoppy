"""
Unit tests for the metric-plots run ID parsers in tsoppy.cli.

- _parse_run_ids: splits a comma- or whitespace-separated string into
  unique run IDs (order kept) and raises typer.BadParameter if any ID
  is not an Illumina run ID:
  YYMMDD_<InstrumentNumber>_[RUO_]<RunNumber>_<FlowCellBarcode>
- _parse_run_id_file: reads run IDs from a file, one or more per line,
  and raises typer.BadParameter if the path is not an existing file.

Run with:
    pytest tests/metric_plots_cliparsers_test.py
"""

from pytest import mark, raises
import typer
from tsoppy.cli import _parse_run_id_file, _parse_run_ids


@mark.parametrize(
    "inputs, want",
    [
        # Valid cases
        (
            "240101_A00123_0001_AHXXXXDSXX, 240101_A00123_0002_AHXXXXDSXX, 240101_A00123_0003_AHXXXXDSXX",
            [
                "240101_A00123_0001_AHXXXXDSXX",
                "240101_A00123_0002_AHXXXXDSXX",
                "240101_A00123_0003_AHXXXXDSXX",
            ],
        ),
        # trim spaces and return run IDs
        (
            "  240101_A00123_0001_AHXXXXDSXX  ,  240101_A00123_0002_AHXXXXDSXX  ,  240101_A00123_0003_AHXXXXDSXX  ",
            [
                "240101_A00123_0001_AHXXXXDSXX",
                "240101_A00123_0002_AHXXXXDSXX",
                "240101_A00123_0003_AHXXXXDSXX",
            ],
        ),
        # ignore empty run IDs and multiple commas
        (
            "240101_A00123_0001_AHXXXXDSXX, 240101_A00123_0002_AHXXXXDSXX, , 240101_A00123_0003_AHXXXXDSXX",
            [
                "240101_A00123_0001_AHXXXXDSXX",
                "240101_A00123_0002_AHXXXXDSXX",
                "240101_A00123_0003_AHXXXXDSXX",
            ],
        ),
        # order is preserved
        (
            "240101_A00123_0003_AHXXXXDSXX, 240101_A00123_0001_AHXXXXDSXX, 240101_A00123_0002_AHXXXXDSXX",
            [
                "240101_A00123_0003_AHXXXXDSXX",
                "240101_A00123_0001_AHXXXXDSXX",
                "240101_A00123_0002_AHXXXXDSXX",
            ],
        ),
        # empty input
        ("", []),
        # run IDs from different instruments
        (
            "261204_M01234_0045_000000000-ABC12",  # MiSeq
            ["261204_M01234_0045_000000000-ABC12"],
        ),
        (
            "261204_NB501234_0123_AH1234BGX2",  # NextSeq 500/550
            ["261204_NB501234_0123_AH1234BGX2"],
        ),
        (
            "261204_VH00123_15_AAC1234M5",  # NextSeq 1000/2000
            ["261204_VH00123_15_AAC1234M5"],
        ),
        (
            "261204_A00123_0250_BH1234DSX2",  # NovaSeq 6000
            ["261204_A00123_0250_BH1234DSX2"],
        ),
        (
            "261204_LH00123_0042_A22ABC1LT3",  # NovaSeq X / X Plus
            ["261204_LH00123_0042_A22ABC1LT3"],
        ),
        (
            "261204_FS10001234_12_BPA12345-1234",  # iSeq 100
            ["261204_FS10001234_12_BPA12345-1234"],
        ),
        # optional RUO_ segment
        ("240101_A00123_RUO_0001_AHXXXXDSXX", ["240101_A00123_RUO_0001_AHXXXXDSXX"]),
        # in case of duplicate run IDs
        (
            "240101_A00123_0001_AHXXXXDSXX, 240101_A00123_0002_AHXXXXDSXX, 240101_A00123_0001_AHXXXXDSXX",
            ["240101_A00123_0001_AHXXXXDSXX", "240101_A00123_0002_AHXXXXDSXX"],
        ),
        # if there is no commas in the run ID
        (
            "240101_A00123_0001_AHXXXXDSXX 240101_A00123_0002_AHXXXXDSXX",
            ["240101_A00123_0001_AHXXXXDSXX", "240101_A00123_0002_AHXXXXDSXX"],
        ),
    ],
)
def test_parse_run_ids(inputs, want):
    assert _parse_run_ids(inputs) == want


@mark.parametrize(
    "inputs",
    [
        "run1",
        "240101_A00123_AHXXXXDSXX",  # missing run number
        "24010_A00123_0001_AHXXXXDSXX",  # bad date
        "240101_A00123_RUO_RUO_0001_AHXXXXDSXX",
        "240101_A00123_0001_AHXXXXDSXX, run2",  # one bad ID fails all
    ],
)
def test_parse_run_ids_invalid(inputs):
    with raises(typer.BadParameter):
        _parse_run_ids(inputs)


@mark.parametrize(
    "inputs, exception, want",
    [
        # if input is a file path
        (
            "tests/test_data/metric_plots_main/metricplots/valid_run_ids.txt",
            None,
            [
                "240101_A00123_0001_AHXXXXDSXX",
                "240101_A00123_0002_AHXXXXDSXX",
                "240101_A00123_0003_AHXXXXDSXX",
                "240101_A00123_0005_AHXXXXDSXX",
                "240101_A00123_0004_AHXXXXDSXX",
            ],
        ),
        # if file does not exist
        (
            "tests/test_data/metric_plots_main/metricplots/non_existent.txt",
            typer.BadParameter,
            [],
        ),
        # if input is a folder
        ("tests/test_data/metric_plots_main/metricplots/", typer.BadParameter, []),
        # if input file is empty
        ("tests/test_data/metric_plots_main/metricplots/empty.txt", None, []),
    ],
)
def test_parse_run_id_file(inputs, exception, want):
    if exception:
        with raises(exception):
            _parse_run_id_file(inputs)
    else:
        assert _parse_run_id_file(inputs) == want
