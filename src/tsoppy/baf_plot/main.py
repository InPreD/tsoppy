"""Create genome-wide variant allele fraction (BAF/VAF) plots for TSO500 DNA samples."""

import logging
from pathlib import Path

import plotnine as p9
import polars as pl

from tsoppy.general.classes import SmallVariantGenomeVcf, WorkflowOutput
from tsoppy.metric_plots.main import MetricPlots

logger = logging.getLogger(__name__)

# Illumina variant classes and the short labels shown in the plot legend.
CLASS_LABELS = {
    "Germline_DB": "GL_DB",
    "Germline_Proxi": "GL_P",
    "Somatic": "SOM",
}
VARIANT_CLASSES = list(CLASS_LABELS)

# Default classes per plot, as in the current report.
DEFAULT_GENOMIC_POSITION_CLASSES = VARIANT_CLASSES
DEFAULT_VARIANT_ORDER_CLASSES = ["Germline_DB"]

# Standard chromosomes (without "chr" prefix) in natural order, and selections.
STANDARD_CHROMOSOMES = [str(number) for number in range(1, 23)] + ["X", "Y"]
CHROMOSOME_SETS = {
    "all": STANDARD_CHROMOSOMES,
    "autosomes": STANDARD_CHROMOSOMES[:22],
    "autosomes+X": STANDARD_CHROMOSOMES[:23],
}

# Columns of the plot table (and the TSV written from it).
PLOT_TABLE_SCHEMA = pl.Schema(
    {
        "variant_ID": pl.String,
        "chrom": pl.String,
        "pos": pl.Int64,
        "genome_pos": pl.Int64,
        "variant_order": pl.Int64,
        "variant_type": pl.String,
        "Illumina_variant_class": pl.String,
        "class_label": pl.String,
        "overlapping_genes": pl.List(pl.String),
        "DP": pl.Int64,
        "AF": pl.Float64,
    }
)

# Columns used from SmallVariantGenomeVcf.merge(); the dtypes are used for the
# empty table of a sample whose VCF has no records with an ALT allele.
MERGED_SCHEMA = pl.Schema(
    {
        "variant_ID": pl.String,
        "variant_type": pl.String,
        "Illumina_variant_class": pl.String,
        "overlapping_genes": pl.List(pl.String),
        "DP": pl.Int32,
        "AF": pl.Float32,
    }
)

# Plot text.
TITLE_TEMPLATE = "BAF plot for {sample_id} ({order} order)"
SUBTITLE_TEMPLATE = (
    "(variants at genomic sites with read depth < {min_dp} have been excluded)"
)
GENOMIC_X_AXIS_TITLE = "Genomic position"
VARIANT_ORDER_X_AXIS_TITLE = "Variant order based on genomic position"
Y_AXIS_TITLE = "Variant allele fraction"
LEGEND_TITLE = "TSO500 class"

# Point styling; legend order follows the key order. Colour-blind safe Okabe-Ito
# colours, as in the TSOPPI report.
CLASS_COLORS = {
    "GL_DB": "#CC79A7",
    "GL_P": "#009E73",
    "SOM": "#000000",
}
POINT_ALPHA = 0.6
POINT_SIZE = 2.5

# Chromosome boundaries and labels.
CHROM_COLOR = "#E00202"
CHROM_LINE_SIZE = 0.4
CHROM_LABEL_SIZE = 7
CHROM_LABEL_Y = 1.07
# Variant-order labels start at the chromosome border, tilted to overlap less.
VARIANT_ORDER_LABEL_ANGLE = 45

# Y-axis and horizontal reference lines; the limit above 1 leaves room for labels.
Y_LIMITS = (0.0, 1.1)
Y_BREAKS = [step / 10 for step in range(11)]
REFERENCE_LINES_Y = [0.0, 0.5, 1.0]
REFERENCE_LINE_COLOR = "#555555"
REFERENCE_LINE_SIZE = 0.6
GRID_LINE_COLOR = "#DDDDDD"

# Output.
PLOT_WIDTH = 16.0
PLOT_HEIGHT = 5.0
DPI = 150
DEFAULT_MIN_DP = 50
GENOMIC_PLOT_NAME = "baf_plot-genomic"
VARIANT_ORDER_PLOT_NAME = "baf_plot-variant_order"


def Generate_baf_plots(
    config_yaml: Path,
    inpred_nomenclature: Path,
    input_directory: Path,
    output_prefix: Path,
    sample_ids: list[str] | None = None,
    min_dp: int = DEFAULT_MIN_DP,
    genomic_position_classes: list[str] = DEFAULT_GENOMIC_POSITION_CLASSES,
    variant_order_classes: list[str] = DEFAULT_VARIANT_ORDER_CLASSES,
    snv_only: bool = False,
    chromosomes: str = "all",
    image_format: str = "png",
    write_table: bool = False,
) -> list[Path]:
    """Create a genomic and a variant-order BAF plot (and optionally TSVs) per sample.

    Files are written as '<output_prefix>_<sample_id>_<plot name>.<ext>'; returns
    the written paths. sample_ids=None selects all DNA samples of the samplesheet.
    Option values are checked by the CLI.
    """
    workflow_output = WorkflowOutput(config_yaml, inpred_nomenclature, input_directory)
    selected = _select_sample_ids(workflow_output, sample_ids)

    # Each sample is processed independently; a missing input file skips that sample.
    written: list[Path] = []
    skipped: list[str] = []
    for sample_id in selected:
        try:
            merged, contig_lengths = _load_sample(workflow_output, sample_id)
        except FileNotFoundError:
            logger.error(f"Skipping BAF plot for sample {sample_id}: input missing.")
            skipped.append(sample_id)
            continue

        layout = _chromosome_layout(contig_lengths, chromosomes)

        genomic_table, _ = _prepare_plot_table(
            merged, layout, min_dp, genomic_position_classes, snv_only
        )
        genome_end = int(layout.get_column("length").sum())
        genomic_plot = _build_plot(
            genomic_table,
            x="genome_pos",
            lines=layout.get_column("offset").to_list() + [genome_end],
            labels=layout.select("chrom", x="midpoint"),
            x_limits=(0, max(genome_end, 1)),
            title=TITLE_TEMPLATE.format(sample_id=sample_id, order="genomic"),
            x_title=GENOMIC_X_AXIS_TITLE,
            min_dp=min_dp,
        )

        order_table, borders = _prepare_plot_table(
            merged, layout, min_dp, variant_order_classes, snv_only
        )
        order_plot = _build_plot(
            order_table,
            x="variant_order",
            lines=borders.get_column("x").to_list(),
            labels=borders,
            x_limits=(0, order_table.height + layout.height + 1),
            title=TITLE_TEMPLATE.format(sample_id=sample_id, order="variant"),
            x_title=VARIANT_ORDER_X_AXIS_TITLE,
            min_dp=min_dp,
            label_angle=VARIANT_ORDER_LABEL_ANGLE,
            label_ha="left",
        )

        for plot_name, plot, plot_table in (
            (GENOMIC_PLOT_NAME, genomic_plot, genomic_table),
            (VARIANT_ORDER_PLOT_NAME, order_plot, order_table),
        ):
            written.extend(
                _write_outputs(
                    plot,
                    plot_table,
                    output_prefix,
                    sample_id,
                    plot_name,
                    image_format,
                    write_table,
                )
            )

    plotted = len(selected) - len(skipped)
    logger.info(
        f"BAF plots: {plotted} of {len(selected)} sample(s) plotted, "
        f"{len(skipped)} skipped {skipped}."
    )
    if plotted == 0:
        logger.error(
            f"No BAF plot could be created for any of the samples {selected} "
            f"in {input_directory}."
        )
        raise FileNotFoundError
    return written


def _select_sample_ids(
    workflow_output: WorkflowOutput, sample_ids: list[str] | None
) -> list[str]:
    """Return the requested sample IDs, or all DNA samples of the samplesheet."""
    if sample_ids is not None:
        unknown = [s for s in sample_ids if not workflow_output.sample_exists(s)]
        if unknown:
            logger.error(
                f"Sample(s) {unknown} not found in samplesheet of "
                f"{workflow_output.root} - expected any of {workflow_output.sample_list}."
            )
            raise ValueError
        return sample_ids

    return (
        workflow_output.samples.filter(
            pl.col(MetricPlots.SAMPLE_TYPE_COL) == MetricPlots.SAMPLESHEET_DNA_VALUE
        )
        .get_column("Sample_ID")
        .to_list()
    )


def _load_sample(
    workflow_output: WorkflowOutput, sample_id: str
) -> tuple[pl.DataFrame, dict[str, int]]:
    """Return the merged small variant table and contig lengths of one sample.

    SmallVariantGenomeVcf.merge() consumes the VCF reader, so create() and merge()
    are called exactly once here, and contigs are read from the reader beforehand.
    """
    vcf_obj = SmallVariantGenomeVcf.create(workflow_output, sample_id)
    contig_lengths = dict(zip(vcf_obj.vcf.seqnames, vcf_obj.vcf.seqlens))

    # merge() fails with a SchemaError when the VCF has no record with an ALT
    # allele (its variant_ID column is all null); such a sample has no variants.
    try:
        merged = vcf_obj.merge(workflow_output)
        # merge() returns None only when it is given an output path.
        assert merged is not None
    except pl.exceptions.SchemaError:
        logger.warning(
            f"No variant records with an ALT allele for sample {sample_id} "
            f"in {vcf_obj.path}."
        )
        merged = pl.DataFrame(schema=MERGED_SCHEMA)

    logger.info(f"Loaded {merged.height} variant records for sample {sample_id}.")
    return merged, contig_lengths


def _chromosome_layout(
    contig_lengths: dict[str, int], chromosomes: str
) -> pl.DataFrame:
    """Return chrom, length, offset and midpoint of the selected standard chromosomes."""
    selected = CHROMOSOME_SETS[chromosomes]

    # Keep standard chromosomes (with or without "chr" prefix) in natural order.
    names = sorted(
        (name for name in contig_lengths if name.removeprefix("chr") in selected),
        key=lambda name: selected.index(name.removeprefix("chr")),
    )
    layout = pl.DataFrame(
        {"chrom": names, "length": [contig_lengths[name] for name in names]},
        schema={"chrom": pl.String, "length": pl.Int64},
    )
    return layout.with_columns(
        offset=pl.col("length").cum_sum() - pl.col("length")
    ).with_columns(midpoint=pl.col("offset") + pl.col("length") // 2)


def _prepare_plot_table(
    merged: pl.DataFrame,
    layout: pl.DataFrame,
    min_dp: int,
    variant_classes: list[str],
    snv_only: bool,
) -> tuple[pl.DataFrame, pl.DataFrame]:
    """Filter the merged table and add plot positions and class label.

    genome_pos is the cumulative genomic position; variant_order is the x-coordinate
    of the variant-order plot. Returns the plot table and the variant-order
    chromosome borders (chrom, x).
    """
    # DRAGEN AF is a per-allele array (ALT, <NON_REF>); LocalApp AF is a scalar.
    # AF is cast via its shortest string to keep the VCF decimal (e.g. 0.042) instead
    # of the float32 approximation (0.041999999...), see ADR-002.
    af = pl.col("AF")
    if isinstance(merged.schema["AF"], pl.Array):
        af = af.arr.first()
    position = pl.col("variant_ID").str.split(":")

    filtered = merged.with_columns(
        chrom=position.list.get(0),
        pos=position.list.get(1).cast(pl.Int64),
        DP=pl.col("DP").cast(pl.Int64),
        AF=af.cast(pl.String).cast(pl.Float64),
    ).filter(
        pl.col("Illumina_variant_class").is_in(variant_classes),
        pl.col("DP") >= min_dp,
        pl.col("AF").is_not_null(),
        (pl.col("variant_type") == "SNV") if snv_only else pl.lit(True),
    )

    # Variants on chromosomes outside the layout cannot be placed on the x-axis.
    chromosome_starts = layout.select("chrom", "offset").with_row_index("chrom_order")
    in_layout = filtered.join(
        chromosome_starts, on="chrom", how="inner", maintain_order="left"
    )
    dropped = filtered.height - in_layout.height
    if dropped:
        logger.warning(
            f"Dropped {dropped} variant(s) on chromosomes outside the plot layout "
            f"{layout.get_column('chrom').to_list()}."
        )

    # As in the TSOPPI [C3] plot, chromosome starts and variants share one axis in
    # genomic order, each taking the next 1-based coordinate. A start has no pos,
    # so it sorts before the variants of its chromosome.
    ordered = (
        pl.concat([chromosome_starts, in_layout], how="diagonal")
        .sort("chrom_order", "pos", nulls_last=False, maintain_order=True)
        .with_row_index("variant_order", offset=1)
    )
    borders = ordered.filter(pl.col("pos").is_null()).select("chrom", x="variant_order")
    plot_table = (
        ordered.filter(pl.col("pos").is_not_null())
        .with_columns(
            genome_pos=pl.col("offset") + pl.col("pos"),
            class_label=pl.col("Illumina_variant_class").replace_strict(CLASS_LABELS),
        )
        .select(list(PLOT_TABLE_SCHEMA))
        .cast(PLOT_TABLE_SCHEMA)
    )
    return plot_table, borders


def _build_plot(
    plot_table: pl.DataFrame,
    x: str,
    lines: list[int],
    labels: pl.DataFrame,
    x_limits: tuple[int, int],
    title: str,
    x_title: str,
    min_dp: int,
    label_angle: float = 0,
    label_ha: str = "center",
) -> p9.ggplot:
    """Build a BAF scatter plot with chromosome lines and labels (chrom at x)."""
    if plot_table.is_empty():
        logger.warning(f"No variants left to plot in '{title}'.")

    # Points are drawn in row order, so somatic rows go last to lie on top.
    points = plot_table.sort(
        pl.col("class_label") == CLASS_LABELS["Somatic"], maintain_order=True
    )
    return (
        p9.ggplot(points, p9.aes(x=x, y="AF", color="class_label"))
        + p9.geom_hline(
            yintercept=REFERENCE_LINES_Y,
            color=REFERENCE_LINE_COLOR,
            size=REFERENCE_LINE_SIZE,
        )
        + p9.geom_vline(xintercept=lines, color=CHROM_COLOR, size=CHROM_LINE_SIZE)
        + p9.geom_text(
            p9.aes(x="x", y="y", label="chrom"),
            data=labels.with_columns(y=pl.lit(CHROM_LABEL_Y)),
            color=CHROM_COLOR,
            size=CHROM_LABEL_SIZE,
            angle=label_angle,
            ha=label_ha,
            inherit_aes=False,
        )
        + p9.geom_point(alpha=POINT_ALPHA, size=POINT_SIZE, stroke=0)
        + p9.scale_color_manual(values=CLASS_COLORS, limits=list(CLASS_COLORS))
        + p9.scale_x_continuous(limits=x_limits, breaks=[])
        + p9.scale_y_continuous(limits=Y_LIMITS, breaks=Y_BREAKS)
        + p9.labs(
            title=title,
            subtitle=SUBTITLE_TEMPLATE.format(min_dp=min_dp),
            x=x_title,
            y=Y_AXIS_TITLE,
            color=LEGEND_TITLE,
        )
        + p9.theme_minimal()
        + p9.theme(
            legend_position="bottom",
            panel_grid_major_x=p9.element_blank(),
            panel_grid_minor=p9.element_blank(),
            panel_grid_major_y=p9.element_line(color=GRID_LINE_COLOR),
            plot_title=p9.element_text(weight="bold", ha="left"),
            plot_subtitle=p9.element_text(ha="left"),
        )
    )


def _write_outputs(
    plot: p9.ggplot,
    plot_table: pl.DataFrame,
    output_prefix: Path,
    sample_id: str,
    plot_name: str,
    image_format: str,
    write_table: bool,
) -> list[Path]:
    """Save the plot (and optionally the plot table as TSV); return written paths."""
    output_prefix.parent.mkdir(parents=True, exist_ok=True)
    stem = f"{output_prefix.name}_{sample_id}_{plot_name}"

    plot_path = output_prefix.with_name(f"{stem}.{image_format}")
    plot.save(plot_path, width=PLOT_WIDTH, height=PLOT_HEIGHT, dpi=DPI, verbose=False)
    logger.info(f"{plot_name} for sample {sample_id} saved to '{plot_path}'.")
    written = [plot_path]

    if write_table:
        # TSV cannot hold lists, so genes are joined into one string.
        table_path = output_prefix.with_name(f"{stem}.tsv")
        plot_table.with_columns(pl.col("overlapping_genes").list.join(",")).write_csv(
            table_path, separator="\t"
        )
        logger.info(
            f"{plot_name} table for sample {sample_id} saved to '{table_path}'."
        )
        written.append(table_path)

    return written
