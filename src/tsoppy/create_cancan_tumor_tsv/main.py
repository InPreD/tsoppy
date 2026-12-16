"""Create CANCAN tumor TSV file."""

import logging
from pathlib import Path

import polars

from tsoppy.general.classes import TmbTraceTsv, WorkflowOutput

# Use logger that was set up in CLI
logger = logging.getLogger(__name__)

_REQUIRED_COLUMNS = [
    "GeneName",
    "Variant_ID",
    "Chromosome",
    "Position",
    "VAF",
    "Depth",
    "Status",
]


def Create_df(
    sample_id: str, tso500_output: Path, config: Path, nomenclature: Path
) -> polars.DataFrame:
    """Create a CANCAN tumor TSV DataFrame from TSO500 workflow output.

    Filters the TMB trace variants to somatic and germline-proximal variants,
    then renames and selects columns for the CANCAN tumor TSV format.
    """
    tmb_trace_tsv = TmbTraceTsv.create(
        WorkflowOutput(config, nomenclature, tso500_output), sample_id
    )

    # Check that all required columns are present in the TMB trace TSV file
    for col in _REQUIRED_COLUMNS:
        if col not in tmb_trace_tsv.ext_table.columns:
            logger.error(f"Missing required column '{col}' in TMB trace TSV file.")
            raise ValueError

    return (
        # Select only variants classified as "Somatic" or "Germline_Proxi"
        tmb_trace_tsv.ext_table.filter(
            polars.col("Status").is_in(["Somatic", "Germline_Proxi"]),
        )
        # Add a column for the sample ID and a column indicating that these are tumor variants
        .with_columns(
            tumor_id=polars.lit(sample_id),
            germline=polars.lit("FALSE"),
        )
        # Select and rename the columns to match the CANCAN tumor TSV format
        .select(
            [
                "tumor_id",
                "GeneName",
                "Variant_ID",
                "Chromosome",
                "Position",
                "VAF",
                "Depth",
                "germline",
            ]
        )
        .rename(
            {
                "GeneName": "gene",
                "Variant_ID": "plot_id",
                "Chromosome": "chr",
                "Position": "start",
                "VAF": "vaf",
                "Depth": "n-tot",
            }
        )
    )
