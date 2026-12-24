from contextlib import nullcontext
from os import path
from pathlib import Path

import polars as pl
from polars.testing import assert_frame_equal
from pytest import mark, raises

from tsoppy.baf_plot.main import (
    PLOT_TABLE_SCHEMA,
    VARIANT_CLASSES,
    Generate_baf_plots,
    _chromosome_layout,
    _prepare_plot_table,
)

# Define path to test data - cannot be absolute due to different paths locally and in CI
test_data_dir = "tests/test_data/baf_plot_main"
general_data_dir = "tests/test_data/general_classes"
nomenclature_yaml = path.join(general_data_dir, "nomenclature.yaml")

# Two-chromosome layout used by the plot table tests.
test_layout = pl.DataFrame(
    {
        "chrom": ["chr1", "chr2"],
        "length": [1000, 500],
        "offset": [0, 1000],
        "midpoint": [500, 1250],
    }
)

# Merged table (LocalApp dtypes) covering the class, depth and layout filters.
test_merged = pl.DataFrame(
    [
        ("chr2:100:A>G", "SNV", "Germline_DB", ["G1"], 100, 0.5),
        ("chr1:200:A>G", "SNV", "Somatic", ["G2"], 50, 0.4),
        ("chr1:300:A>G", "SNV", "Germline_Proxi", [], 49, 0.2),
        ("chr1:500:A>G", "SNV", "VCF_filtered", ["G5"], 100, 0.1),
        ("chrM:10:A>G", "SNV", "Somatic", [], 100, 0.9),
    ],
    schema={
        "variant_ID": pl.String,
        "variant_type": pl.String,
        "Illumina_variant_class": pl.String,
        "overlapping_genes": pl.List(pl.String),
        "DP": pl.Int32,
        "AF": pl.Float32,
    },
    orient="row",
)


@mark.parametrize(
    "inputs, want",
    [
        (
            # natural order (chr2 before chr10, X and Y last), non-standard contigs
            # ignored, cumulative offsets and centred midpoints
            (
                {"chrY": 10, "chr10": 20, "chrM": 16, "chrX": 30, "chr2": 40},
                "all",
            ),
            {
                "chrom": ["chr2", "chr10", "chrX", "chrY"],
                "length": [40, 20, 30, 10],
                "offset": [0, 40, 60, 90],
                "midpoint": [20, 50, 75, 95],
            },
        ),
        (
            # contigs without "chr" prefix, autosomes and X only
            ({"Y": 30, "X": 20, "2": 40, "1": 10}, "autosomes+X"),
            {
                "chrom": ["1", "2", "X"],
                "length": [10, 40, 20],
                "offset": [0, 10, 50],
                "midpoint": [5, 30, 60],
            },
        ),
    ],
)
def test_chromosome_layout(inputs, want):
    got = _chromosome_layout(*inputs)
    assert_frame_equal(
        got,
        pl.DataFrame(
            want,
            schema={
                "chrom": pl.String,
                "length": pl.Int64,
                "offset": pl.Int64,
                "midpoint": pl.Int64,
            },
        ),
    )


@mark.parametrize(
    "inputs, want",
    [
        (
            # DP == min_dp kept, DP < min_dp, other classes and chromosomes outside
            # the layout dropped; labels mapped and rows sorted by genomic position;
            # variant order counts chromosome starts (chr1 at 1, chr2 at 3)
            (test_merged, 50, VARIANT_CLASSES, False),
            pl.DataFrame(
                {
                    "variant_ID": ["chr1:200:A>G", "chr2:100:A>G"],
                    "chrom": ["chr1", "chr2"],
                    "pos": [200, 100],
                    "genome_pos": [200, 1100],
                    "variant_order": [2, 4],
                    "variant_type": ["SNV", "SNV"],
                    "Illumina_variant_class": ["Somatic", "Germline_DB"],
                    "class_label": ["SOM", "GL_DB"],
                    "overlapping_genes": [["G2"], ["G1"]],
                    "DP": [50, 100],
                    "AF": [0.4, 0.5],
                },
                schema=PLOT_TABLE_SCHEMA,
            ),
        ),
        (
            # DRAGEN dtypes (per-allele AF array), AF of the first ALT allele
            (
                pl.DataFrame(
                    {
                        "variant_ID": ["chr1:10:A>G"],
                        "variant_type": ["SNV"],
                        "Illumina_variant_class": ["Germline_Proxi"],
                        "overlapping_genes": [["G1"]],
                        "DP": [100],
                        "AF": [[0.25, 0.0]],
                    },
                    schema_overrides={
                        "DP": pl.Int32,
                        "AF": pl.Array(pl.Float32, 2),
                    },
                ),
                0,
                VARIANT_CLASSES,
                False,
            ),
            pl.DataFrame(
                {
                    "variant_ID": ["chr1:10:A>G"],
                    "chrom": ["chr1"],
                    "pos": [10],
                    "genome_pos": [10],
                    "variant_order": [2],
                    "variant_type": ["SNV"],
                    "Illumina_variant_class": ["Germline_Proxi"],
                    "class_label": ["GL_P"],
                    "overlapping_genes": [["G1"]],
                    "DP": [100],
                    "AF": [0.25],
                },
                schema=PLOT_TABLE_SCHEMA,
            ),
        ),
        (
            # selected classes only; chr1 without variants still takes a start
            # coordinate (chr1 at 1, chr2 at 2)
            (test_merged, 50, ["Germline_DB"], False),
            pl.DataFrame(
                {
                    "variant_ID": ["chr2:100:A>G"],
                    "chrom": ["chr2"],
                    "pos": [100],
                    "genome_pos": [1100],
                    "variant_order": [3],
                    "variant_type": ["SNV"],
                    "Illumina_variant_class": ["Germline_DB"],
                    "class_label": ["GL_DB"],
                    "overlapping_genes": [["G1"]],
                    "DP": [100],
                    "AF": [0.5],
                },
                schema=PLOT_TABLE_SCHEMA,
            ),
        ),
        (
            # snv_only keeps SNVs and drops other variant types
            (
                pl.DataFrame(
                    [
                        ("chr1:10:A>G", "SNV", "Germline_DB", ["G1"], 100, 0.5),
                        ("chr1:20:AT>A", "deletion", "Germline_DB", ["G2"], 100, 0.5),
                    ],
                    schema=test_merged.schema,
                    orient="row",
                ),
                0,
                VARIANT_CLASSES,
                True,
            ),
            pl.DataFrame(
                {
                    "variant_ID": ["chr1:10:A>G"],
                    "chrom": ["chr1"],
                    "pos": [10],
                    "genome_pos": [10],
                    "variant_order": [2],
                    "variant_type": ["SNV"],
                    "Illumina_variant_class": ["Germline_DB"],
                    "class_label": ["GL_DB"],
                    "overlapping_genes": [["G1"]],
                    "DP": [100],
                    "AF": [0.5],
                },
                schema=PLOT_TABLE_SCHEMA,
            ),
        ),
        (
            # all rows filtered gives an empty table with the plot table schema
            (test_merged, 10000, VARIANT_CLASSES, False),
            pl.DataFrame(schema=PLOT_TABLE_SCHEMA),
        ),
    ],
)
def test_prepare_plot_table(inputs, want):
    merged, min_dp, variant_classes, snv_only = inputs
    got, _ = _prepare_plot_table(merged, test_layout, min_dp, variant_classes, snv_only)
    assert_frame_equal(got, want, check_exact=True)


@mark.parametrize(
    "inputs, exception, want",
    [
        (
            # DRAGEN run, all DNA samples with tables; sample1 has no variants and
            # the variant-order plot keeps only Germline_DB by default
            (path.join(general_data_dir, "dragen/standard"), None, True),
            nullcontext(),
            (
                [
                    f"run_{sample}_baf_plot-{plot}.{ext}"
                    for sample in ("sample1", "sample2")
                    for plot in ("genomic", "variant_order")
                    for ext in ("png", "tsv")
                ],
                [0, 0, 5, 2],
            ),
        ),
        (
            # LocalApp run, selected sample, plot only
            (path.join(general_data_dir, "localapp/standard"), ["sample2"], False),
            nullcontext(),
            (
                [
                    "run_sample2_baf_plot-genomic.png",
                    "run_sample2_baf_plot-variant_order.png",
                ],
                [],
            ),
        ),
        (
            # sample ID not in the samplesheet
            (path.join(general_data_dir, "dragen/standard"), ["unknown"], False),
            raises(ValueError),
            ([], []),
        ),
        (
            # small variant genome VCF missing for all samples
            (path.join(test_data_dir, "Generate_baf_plots/missing_vcf"), None, False),
            raises(FileNotFoundError),
            ([], []),
        ),
    ],
)
def test_generate_baf_plots(inputs, exception, want, tmp_path):
    with exception:
        got = Generate_baf_plots(
            config_yaml=Path("config.yaml"),
            inpred_nomenclature=Path(nomenclature_yaml),
            input_directory=Path(inputs[0]),
            output_prefix=tmp_path / "run",
            sample_ids=inputs[1],
            write_table=inputs[2],
        )
        assert got == [tmp_path / name for name in want[0]]
        assert all(file.is_file() for file in got)
        tables = [pl.read_csv(f, separator="\t") for f in got if f.suffix == ".tsv"]
        assert [table.height for table in tables] == want[1]
        assert all(table.columns == list(PLOT_TABLE_SCHEMA) for table in tables)
