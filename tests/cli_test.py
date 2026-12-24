"""CLI module unit tests for tsoppy."""

from contextlib import nullcontext
from pytest import mark, raises
import typer
from tsoppy.cli import _parse_run_id_file, _parse_run_ids, _parse_sample_ids


@mark.parametrize(
    "inputs, exception, want",
    [
        # Valid cases
        # comma-separated run IDs
        (
            "240101_A00123_0001_AHXXXXDSXX,240101_A00123_0002_AHXXXXDSXX,240101_A00123_0003_AHXXXXDSXX",
            nullcontext(),
            [
                "240101_A00123_0001_AHXXXXDSXX",
                "240101_A00123_0002_AHXXXXDSXX",
                "240101_A00123_0003_AHXXXXDSXX",
            ],
        ),
        # order is preserved
        (
            "240101_A00123_0003_AHXXXXDSXX,240101_A00123_0001_AHXXXXDSXX,240101_A00123_0002_AHXXXXDSXX",
            nullcontext(),
            [
                "240101_A00123_0003_AHXXXXDSXX",
                "240101_A00123_0001_AHXXXXDSXX",
                "240101_A00123_0002_AHXXXXDSXX",
            ],
        ),
        # duplicate run IDs are removed
        (
            "240101_A00123_0001_AHXXXXDSXX,240101_A00123_0002_AHXXXXDSXX,240101_A00123_0001_AHXXXXDSXX",
            nullcontext(),
            ["240101_A00123_0001_AHXXXXDSXX", "240101_A00123_0002_AHXXXXDSXX"],
        ),
        # run IDs from different instruments
        (
            "261204_M01234_0045_000000000-ABC12",  # MiSeq
            nullcontext(),
            ["261204_M01234_0045_000000000-ABC12"],
        ),
        (
            "261204_NB501234_0123_AH1234BGX2",  # NextSeq 500/550
            nullcontext(),
            ["261204_NB501234_0123_AH1234BGX2"],
        ),
        (
            "261204_VH00123_15_AAC1234M5",  # NextSeq 1000/2000
            nullcontext(),
            ["261204_VH00123_15_AAC1234M5"],
        ),
        (
            "261204_A00123_0250_BH1234DSX2",  # NovaSeq 6000
            nullcontext(),
            ["261204_A00123_0250_BH1234DSX2"],
        ),
        (
            "261204_LH00123_0042_A22ABC1LT3",  # NovaSeq X / X Plus
            nullcontext(),
            ["261204_LH00123_0042_A22ABC1LT3"],
        ),
        (
            "261204_FS10001234_12_BPA12345-1234",  # iSeq 100
            nullcontext(),
            ["261204_FS10001234_12_BPA12345-1234"],
        ),
        # optional RUO_ segment
        (
            "240101_A00123_RUO_0001_AHXXXXDSXX",
            nullcontext(),
            ["240101_A00123_RUO_0001_AHXXXXDSXX"],
        ),
        # Invalid cases
        # not a run ID
        ("run1", raises(typer.BadParameter), []),
        # prefixed run ID
        ("x_240101_A00123_0001_AHXXXXDSXX", raises(typer.BadParameter), []),
        # suffixed run ID
        ("240101_A00123_0001_AHXXXXDSXX_old", raises(typer.BadParameter), []),
        # empty input
        ("", raises(typer.BadParameter), []),
        # spaces around run IDs
        (
            "  240101_A00123_0001_AHXXXXDSXX  ,  240101_A00123_0002_AHXXXXDSXX  ,  240101_A00123_0003_AHXXXXDSXX  ",
            raises(typer.BadParameter),
            [],
        ),
        # whitespace-separated run IDs
        (
            "240101_A00123_0001_AHXXXXDSXX 240101_A00123_0002_AHXXXXDSXX",
            raises(typer.BadParameter),
            [],
        ),
        # empty run ID between commas
        (
            "240101_A00123_0001_AHXXXXDSXX,240101_A00123_0002_AHXXXXDSXX,,240101_A00123_0003_AHXXXXDSXX",
            raises(typer.BadParameter),
            [],
        ),
        # one bad run ID fails all
        ("240101_A00123_0001_AHXXXXDSXX,run2", raises(typer.BadParameter), []),
    ],
)
def test_parse_run_ids(inputs, exception, want):
    with exception:
        assert _parse_run_ids(inputs) == want


@mark.parametrize(
    "inputs, exception, want",
    [
        # Valid cases
        # one run ID per line
        (
            "tests/test_data/metric_plots_main/metricplots/valid_run_ids.txt",
            nullcontext(),
            [
                "240101_A00123_0002_AHXXXXDSXX",
                "240101_A00123_0003_AHXXXXDSXX",
                "240101_A00123_0005_AHXXXXDSXX",
                "240101_A00123_0004_AHXXXXDSXX",
            ],
        ),
        # empty file
        ("tests/test_data/metric_plots_main/metricplots/empty.txt", nullcontext(), []),
        # Invalid cases
        # file does not exist
        (
            "tests/test_data/metric_plots_main/metricplots/non_existent.txt",
            raises(typer.BadParameter),
            [],
        ),
        # path is a folder
        (
            "tests/test_data/metric_plots_main/metricplots/",
            raises(typer.BadParameter),
            [],
        ),
        # multiple run IDs on one line
        (
            "tests/test_data/metric_plots_main/metricplots/multiple_run_ids_per_line.txt",
            raises(typer.BadParameter),
            [],
        ),
    ],
)
def test_parse_run_id_file(inputs, exception, want):
    with exception:
        assert _parse_run_id_file(inputs) == want


@mark.parametrize(
    "inputs, exception, want",
    [
        # Valid cases
        # comma-separated sample IDs
        ("sample1,sample2", nullcontext(), ["sample1", "sample2"]),
        # duplicate sample IDs are removed
        ("sample1,sample2,sample1", nullcontext(), ["sample1", "sample2"]),
        # Invalid cases
        # empty input
        ("", raises(typer.BadParameter), []),
        # spaces around sample IDs
        (" sample1, sample2", raises(typer.BadParameter), []),
        # whitespace-separated sample IDs
        ("sample1 sample2", raises(typer.BadParameter), []),
        # empty sample ID between commas
        ("sample1,,sample2", raises(typer.BadParameter), []),
        # trailing comma
        ("sample1,", raises(typer.BadParameter), []),
    ],
)
def test_parse_sample_ids(inputs, exception, want):
    with exception:
        assert _parse_sample_ids(inputs) == want
