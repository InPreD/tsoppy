from enum import Enum
from typing import Annotated, Optional
from pathlib import Path

import typer

app = typer.Typer()


class RunMode(str, Enum):
    batch = "batch"
    sample = "sample"


@app.command()
def main(
    gene_reference: Annotated[
        Path,
        typer.Option(
            "--gene-reference",
            "-g",
            exists=True,
            dir_okay=False,
            help="Annotation file with gene reference strand direction, list in .txt format.",
        ),
    ],
    gene_manifest: Annotated[
        Path,
        typer.Option(
            "--gene-manifest",
            "-m",
            exists=True,
            dir_okay=False,
            help="TSO500 gene manifest file, list in .txt format.",
        ),
    ],
    mode: Annotated[
        RunMode,
        typer.Option(
            "--mode",
            help="Run mode: Default is 'batch' and requires -i; 'sample' requires -s and -r.",
        ),
    ] = RunMode.batch,
    batch_output: Annotated[
        Optional[Path],
        typer.Option(
            "--batch-output",
            "-i",
            exists=True,
            dir_okay=True,
            help=(
                "Batch output folder named as 260305_AAAAAA_BBBB_CCCCCCCCCC. "
                "Required when --mode=batch."
            ),
        ),
    ] = None,
    sample_id_file: Annotated[
        Optional[Path],
        typer.Option(
            "--sample-id-file",
            "-s",
            exists=True,
            dir_okay=False,
            help="Sample ID file in .txt format. Required when --mode=sample.",
        ),
    ] = None,
    run_id_file: Annotated[
        Optional[Path],
        typer.Option(
            "--run-id-file",
            "-r",
            exists=True,
            dir_okay=False,
            help="Run ID file in .txt format. Required when --mode=sample.",
        ),
    ] = None,
    score_threshold: Annotated[
        Optional[float],
        typer.Option(
            "--score-threshold",
            "-S",
            min=0,
            max=1,
            help="Optional score filtering threshold between 0 and 1.",
        ),
    ] = None,
):
    """Create QC table and FuSViz table from LocalApp or DRAGEN batch output."""

    if mode is RunMode.batch:
        if batch_output is None:
            raise typer.BadParameter(
                "--batch-output / -i is required when --mode=batch."
            )
        if sample_id_file is not None or run_id_file is not None:
            raise typer.BadParameter(
                "--sample-id-file / -s and --run-id-file / -r "
                "must not be used when --mode=batch."
            )

        print(f"Running in batch mode using: {batch_output}")

    elif mode is RunMode.sample:
        if sample_id_file is None or run_id_file is None:
            raise typer.BadParameter(
                "--sample-id-file / -s and --run-id-file / -r "
                "are both required when --mode=sample."
            )
        if batch_output is not None:
            raise typer.BadParameter(
                "--batch-output / -i must not be used when --mode=sample."
            )

        print(f"Running in sample mode using: {sample_id_file} and {run_id_file}")

    # Remaining processing code :..
    # !!! Include the MetricsOutput.tsv
    print(
        mode,
        batch_output,
        gene_reference,
        gene_manifest,
        sample_id_file,
        run_id_file,
        score_threshold,
    )
    #


if __name__ == "__main__":
    app()
