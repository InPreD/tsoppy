"""This module contains the CLI commands for tsoppy."""

import importlib.metadata
import logging
import re
from dataclasses import dataclass
from enum import Enum
from pathlib import Path
from typing import Annotated

import typer

from tsoppy.add_variant_summary.main import Summarise_variant_output
from tsoppy.baf_plot.main import (
    DEFAULT_GENOMIC_POSITION_CLASSES,
    DEFAULT_MIN_DP,
    DEFAULT_VARIANT_ORDER_CLASSES,
    VARIANT_CLASSES,
    Generate_baf_plots,
)
from tsoppy.metric_plots.main import MetricPlots
from tsoppy.metric_plots.plotting import Generate_qc_plots

app = typer.Typer()

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s %(levelname)s: %(message)s",
    datefmt="%Y/%m/%d %H:%M:%S",
)
logger = logging.getLogger(__name__)

app_version = importlib.metadata.version("tsoppy")


class WorkflowType(str, Enum):
    """Supported workflow types for metric plotting."""

    DRAGEN = "dragen"
    LOCALAPP = "localapp"


class ChromosomeSet(str, Enum):
    """Supported chromosome selections for BAF plots."""

    ALL = "all"
    AUTOSOMES = "autosomes"
    AUTOSOMES_X = "autosomes+X"


class ImageFormat(str, Enum):
    """Supported image formats for BAF plots."""

    PNG = "png"
    SVG = "svg"


@dataclass
class CommonOptions:
    """Holds common input options."""

    nomenclature: Path
    config: Path


# YYMMDD_<InstrumentNumber>_[RUO_]<RunNumber>_<FlowCellBarcode>
RUN_ID_PATTERN = re.compile(r"\d{6}_[A-Za-z0-9]+_(?:RUO_)?\d+_[A-Za-z0-9-]+")


def _parse_run_ids(value: str) -> list[str]:
    """Split a comma-separated run ID string into unique IDs."""
    ids = value.split(",")
    invalid = [run_id for run_id in ids if not RUN_ID_PATTERN.fullmatch(run_id)]
    if invalid:
        logger.error(f"Invalid Illumina run ID(s): {', '.join(invalid)}.")
        raise typer.BadParameter("Bad run ID.")
    return list(dict.fromkeys(ids))


def _parse_run_id_file(value: str) -> list[str]:
    """Read run IDs from a file, one run ID per line."""
    path = Path(value)

    if not path.is_file():
        raise typer.BadParameter(f"File '{value}' does not exist or is not a file.")

    run_ids = [line for line in path.read_text().splitlines() if line.strip()]
    invalid = [run_id for run_id in run_ids if not RUN_ID_PATTERN.fullmatch(run_id)]
    if invalid:
        message = f"Invalid run ID(s) in '{value}': {', '.join(invalid)}"
        logger.error(message)
        raise typer.BadParameter(message)

    return list(dict.fromkeys(run_ids))


def _parse_sample_ids(value: str) -> list[str]:
    """Split a comma-separated sample ID string into unique IDs."""
    ids = value.split(",")
    invalid = [sample_id for sample_id in ids if not re.fullmatch(r"\S+", sample_id)]
    if invalid:
        logger.error(f"Invalid sample ID(s): {invalid}.")
        raise typer.BadParameter("Bad sample ID.")
    return list(dict.fromkeys(ids))


def _parse_variant_classes(value: str) -> list[str]:
    """Split comma-separated variant classes and check that each is supported."""
    variant_classes = value.split(",")
    invalid = [c for c in variant_classes if c not in VARIANT_CLASSES]
    if invalid:
        message = (
            f"Invalid variant class(es) {invalid} - expected any of {VARIANT_CLASSES}."
        )
        logger.error(message)
        raise typer.BadParameter(message)
    return variant_classes


@app.callback()
def main(
    ctx: typer.Context,
    config: Annotated[
        Path | None,
        typer.Option("--config", help="Path to tsoppy config file.", exists=True),
    ] = None,
    nomenclature: Annotated[
        Path | None,
        typer.Option("--nomenclature", help="Path to inpred nomenclature file."),
    ] = None,
):
    """
    This is the main entry point for the tsoppy CLI application. It sets up the
    context object with commonOptions that can be accessed by subcommands.
    """
    ctx.obj = CommonOptions(nomenclature=nomenclature, config=config)


@app.command()
def version():
    """Print the version of tsoppy."""
    print(f"tsoppy version {app_version}")


@app.command()
def metric_plots(
    input_glob: Annotated[
        str,
        typer.Option(
            help=(
                "Glob pattern matching workflow output directories "
                "whose final directory name is the sequencing run ID. "
                "Example:"
                " 'results/*/*' "
            ),
        ),
    ],
    inpred_nomenclature: Annotated[
        Path,
        typer.Option(
            exists=True,
            file_okay=True,
            dir_okay=False,
            readable=True,
            resolve_path=True,
            help="InPreD nomenclature YAML.",
        ),
    ],
    config_yaml: Annotated[
        Path,
        typer.Option(
            exists=True,
            file_okay=True,
            dir_okay=False,
            readable=True,
            resolve_path=True,
            help="Workflow configuration YAML.",
        ),
    ] = Path("config.yaml"),
    run_ids: Annotated[
        # Annotated as str, not list[str], because typer/click treats a
        # list[str]-annotated option as repeatable and would wrap this
        # parser's own list return value in another list. The annotation
        # only controls CLI parsing arity; the parser is what actually
        # decides the value this function receives.
        str | None,
        typer.Option(
            parser=_parse_run_ids,
            metavar="TEXT",
            help=(
                "Comma-separated run IDs to include in the generated master metrics "
                "table. If neither --run-ids nor --run-id-file is provided, all runs "
                "matched by --input-glob are included. Mutually exclusive with "
                "--run-id-file."
            ),
        ),
    ] = None,
    run_id_file: Annotated[
        # Stays annotated as str, not Path: Typer re-wraps a Path-annotated
        # option's parsed value in Path(...) again after the parser= runs,
        # which crashes since our parser returns a list[str]. _parse_run_id_file
        # does its own existence check instead of relying on typer.Option's
        # exists=True (which only applies to Path-annotated options).
        str | None,
        typer.Option(
            parser=_parse_run_id_file,
            metavar="FILE",
            help=(
                "Text file containing run IDs for generation of the master metrics "
                "table, one run ID per line. If neither "
                "--run-id-file nor --run-ids is provided, all runs matched by "
                "--input-glob are included. Mutually exclusive with --run-ids."
            ),
        ),
    ] = None,
    plot_run_ids: Annotated[
        # See the run_ids option above for why this stays annotated as str.
        str | None,
        typer.Option(
            parser=_parse_run_ids,
            metavar="TEXT",
            help=(
                "Comma-separated list of run IDs to include in plot. "
                "Mutually exclusive with --plot-run-id-file."
            ),
        ),
    ] = None,
    plot_run_id_file: Annotated[
        # See the run_id_file option above for why this stays annotated as str.
        str | None,
        typer.Option(
            parser=_parse_run_id_file,
            metavar="FILE",
            help=(
                "Text file containing run IDs to select for plotting, one run ID "
                "per line. Mutually exclusive with --plot-run-ids."
            ),
        ),
    ] = None,
    plot_last_runs: Annotated[
        int | None,
        typer.Option(
            min=1,
            help=(
                "Plot the most recent N runs for the selected workflow. "
                "Mutually exclusive with --plot-run-ids and "
                "--plot-run-id-file."
            ),
        ),
    ] = None,
    plot_workflow: Annotated[
        WorkflowType | None,
        typer.Option(
            help=(
                "Workflow whose runs will be plotted. If no plot run selector is "
                "provided, the last 10 runs for this workflow are plotted."
            ),
        ),
    ] = None,
    plot_output: Annotated[
        Path | None,
        typer.Option(
            help=(
                "Path to write the QC plot PDF to. Defaults to "
                "'<plot-workflow>_metric_plots.pdf' in the current directory."
            ),
        ),
    ] = None,
):
    """Create metrics tables and optionally generate QC plots."""
    logger.info("Creating metrics master table and joint QC.")

    # The mutual-exclusivity checks below all run here in the function body
    # rather than as per-option callbacks: Click invokes option callbacks in
    # command-line argument order, not declaration order, so a callback
    # checking ctx.params for another option could silently miss a conflict
    # depending on the order options are typed on the command line.
    if run_ids is not None and run_id_file is not None:
        message = "--run-id-file cannot be used with --run-ids."
        logger.error(message)
        raise typer.BadParameter(message)

    if plot_run_ids is not None and plot_run_id_file is not None:
        message = "--plot-run-id-file cannot be used with --plot-run-ids."
        logger.error(message)
        raise typer.BadParameter(message)

    plot_run_selection_given = plot_run_ids is not None or plot_run_id_file is not None

    prepare_plot_frames = (
        plot_workflow is not None
        or plot_last_runs is not None
        or plot_run_selection_given
    )

    # --plot-last-runs is a separate selection mode.
    if plot_last_runs is not None and plot_run_selection_given:
        message = (
            "--plot-last-runs cannot be combined with "
            "--plot-run-ids or --plot-run-id-file."
        )
        logger.error(message)
        raise typer.BadParameter(message)

    if prepare_plot_frames and plot_workflow is None:
        message = "--plot-workflow is required when plotting is requested."
        logger.error(message)
        raise typer.BadParameter(message)

    # run_ids/run_id_file are already parsed into a list by the options'
    # parser=, if given.
    resolved_run_ids = run_ids if run_ids is not None else run_id_file

    metric_plotter = MetricPlots(
        config_yaml=config_yaml,
        inpred_nomenclature=inpred_nomenclature,
        input_glob=input_glob,
        run_ids=resolved_run_ids,
    )

    master, joint_qc = metric_plotter.generate_metrics_tables()

    logger.info("Metrics master table and joint QC files created.")

    if prepare_plot_frames:
        # plot_run_ids/plot_run_id_file are already parsed into a list by the
        # options' parser=, if given.
        plotting_run_ids = (
            plot_run_ids if plot_run_ids is not None else plot_run_id_file
        )

        if plotting_run_ids is not None:
            # dict.fromkeys deduplicates while preserving order.
            plotting_run_ids = list(dict.fromkeys(plotting_run_ids))

        if plot_workflow is None:
            logger.error(
                "Internal error: --plot-workflow was not resolved before "
                "plot selection despite passing the earlier validation."
            )
            raise RuntimeError

        plot_frame, plot_joint_qc = metric_plotter.select_plot_data(
            master=master,
            joint_qc=joint_qc,
            workflow_type=plot_workflow.value,
            plot_last_runs=plot_last_runs,
            plot_run_ids=plotting_run_ids,
        )

        logger.info(
            f"Prepared {plot_frame.height} metric rows and "
            f"{plot_joint_qc.height} joint QC rows for {plot_workflow.value} plotting."
        )

        output_pdf = plot_output or Path(f"{plot_workflow.value}_metric_plots.pdf")

        Generate_qc_plots(
            metrics_table=plot_frame,
            joint_qc_table=plot_joint_qc,
            workflow=plot_workflow.value,
            output_pdf=output_pdf,
        )


@app.command()
def add_variant_summary(
    config_yaml: Annotated[
        Path, typer.Option("--config-yaml", "-c", help="Path to the config file.")
    ],
    inpred_nomenclature: Annotated[
        Path,
        typer.Option(
            "--inpred-nomenclature", "-i", help="Path to the inpred nomenclature file."
        ),
    ],
    results_directory: Annotated[
        Path,
        typer.Option(
            "--results-directory",
            "-r",
            help="path to the directory containing *_CombinedVariantOutput.tsv files.",
        ),
    ],
    output_file: Annotated[
        Path, typer.Option("--output-file", "-o", help="Path to the output file.")
    ],
):
    """Parse *_CombinedVariantOutput.tsv files into a variant summary table."""
    Summarise_variant_output(
        config_yaml, inpred_nomenclature, results_directory, output_file
    )


@app.command()
def baf_plot(
    ctx: typer.Context,
    input_directory: Annotated[
        Path,
        typer.Option(
            "--input",
            exists=True,
            file_okay=False,
            dir_okay=True,
            readable=True,
            resolve_path=True,
            help="TSO500 run root directory containing 'Logs_Intermediates/'.",
        ),
    ],
    output: Annotated[
        Path,
        typer.Option(
            "--output",
            dir_okay=False,
            help=(
                "Output path without extension; files are written as "
                "'<output>_<sample_id>_baf_plot-<genomic|variant_order>.<format>'. "
                "Missing folders are created."
            ),
        ),
    ],
    sample_ids: Annotated[
        # Annotated as str for the same reason as metric_plots' --run-ids.
        str | None,
        typer.Option(
            "--sample-ids",
            parser=_parse_sample_ids,
            metavar="TEXT",
            help=(
                "Comma-separated list of sample IDs to plot. If not provided, all DNA samples "
                "in the samplesheet are plotted."
            ),
        ),
    ] = None,
    min_dp: Annotated[
        int,
        typer.Option(
            "--min-dp",
            min=0,
            help="Exclude variants at sites with read depth below this value.",
        ),
    ] = DEFAULT_MIN_DP,
    genomic_position_classes: Annotated[
        # Annotated as str for the same reason as metric_plots' --run-ids.
        str,
        typer.Option(
            "--genomic-position-classes",
            parser=_parse_variant_classes,
            metavar="TEXT",
            help=(
                "Comma-separated list of Illumina variant classes to be included in the genomic plot. "
                f"Any of: {','.join(VARIANT_CLASSES)}."
            ),
        ),
    ] = ",".join(DEFAULT_GENOMIC_POSITION_CLASSES),
    variant_order_classes: Annotated[
        # Annotated as str for the same reason as metric_plots' --run-ids.
        str,
        typer.Option(
            "--variant-order-classes",
            parser=_parse_variant_classes,
            metavar="TEXT",
            help=(
                "Comma-separated list of Illumina variant classes to be included in the variant-order plot. "
                f"Any of: {','.join(VARIANT_CLASSES)}."
            ),
        ),
    ] = ",".join(DEFAULT_VARIANT_ORDER_CLASSES),
    snv_only: Annotated[
        bool,
        typer.Option("--snv-only", help="Plot SNVs only."),
    ] = False,
    chromosomes: Annotated[
        ChromosomeSet,
        typer.Option(
            "--chromosomes",
            help="Chromosomes to show: chr1-22, X and Y ('all'), or a subset.",
        ),
    ] = ChromosomeSet.ALL,
    image_format: Annotated[
        ImageFormat,
        typer.Option("--format", help="Image format of the plots. (png or svg)"),
    ] = ImageFormat.PNG,
    write_table: Annotated[
        bool,
        typer.Option(
            "--write-table",
            help="Write the plotted variants of each plot to TSV.",
        ),
    ] = False,
):
    """Create genome-wide variant allele fraction (BAF/VAF) plots for DNA samples."""
    # Common options are optional for the app callback (ADR-003); require them here.
    common: CommonOptions = ctx.obj
    for name, value in (
        ("--config", common.config),
        ("--nomenclature", common.nomenclature),
    ):
        if value is None:
            message = f"{name} must be given before the subcommand for baf-plot."
            logger.error(message)
            raise typer.BadParameter(message)

    Generate_baf_plots(
        config_yaml=common.config,
        inpred_nomenclature=common.nomenclature,
        input_directory=input_directory,
        output_prefix=output_prefix,
        sample_ids=sample_ids,  # ty: ignore[invalid-argument-type]
        min_dp=min_dp,
        genomic_position_classes=genomic_position_classes,  # ty: ignore[invalid-argument-type]
        variant_order_classes=variant_order_classes,  # ty: ignore[invalid-argument-type]
        snv_only=snv_only,
        chromosomes=chromosomes.value,
        image_format=image_format.value,
        write_table=write_table,
    )
