from contextlib import nullcontext
from os import path

import polars
from polars.testing import assert_frame_equal
from pytest import mark, raises

from tsoppy.create_cancan_tumor_tsv.main import Create_df

# Define path to test data - cannot be absolute due to different paths locally and in CI
test_data_dir = "tests/test_data/general_classes"


@mark.parametrize(
    "inputs, exception, want",
    [
        (
            # successfully create tumor TSV from dragen standard output
            (
                "sample2",
                path.join(test_data_dir, "dragen/standard"),
                "config.yaml",
                path.join(test_data_dir, "nomenclature.yaml"),
            ),
            nullcontext(),
            polars.DataFrame(
                {
                    "tumor_id": ["sample2", "sample2", "sample2"],
                    "gene": ["SYN_GENE_X", "SYN_GENE_B", "SYN_GENE_D"],
                    "plot_id": [
                        "chr1:1200000:CTGAAAGAGC>GTGAAAGAGT",
                        "chr1:5000000:G>A",
                        "chr1:7000000:C>T",
                    ],
                    "chr": ["chr1", "chr1", "chr1"],
                    "start": [1200000, 5000000, 7000000],
                    "vaf": [0.042, 0.7738, 1.0],
                    "n-tot": [256, 546, 186],
                    "germline": ["FALSE", "FALSE", "FALSE"],
                }
            ),
        ),
        (
            # successfully create tumor TSV from localapp standard output
            (
                "sample2",
                path.join(test_data_dir, "localapp/standard"),
                "config.yaml",
                path.join(test_data_dir, "nomenclature.yaml"),
            ),
            nullcontext(),
            polars.DataFrame(
                {
                    "tumor_id": ["sample2", "sample2", "sample2", "sample2"],
                    "gene": ["SYN_GENE_X", "SYN_GENE_B", "SYN_GENE_B", "SYN_GENE_D"],
                    "plot_id": [
                        "chr1:1200000:CTGAAAGAGC>GTGAAAGAGT",
                        "chr1:3000000:G>A",
                        "chr1:5000000:G>A",
                        "chr1:7000000:C>T",
                    ],
                    "chr": ["chr1", "chr1", "chr1", "chr1"],
                    "start": [1200000, 3000000, 5000000, 7000000],
                    "vaf": [0.042, 0.015, 0.7738, 1.0],
                    "n-tot": [256, 123, 546, 186],
                    "germline": ["FALSE", "FALSE", "FALSE", "FALSE"],
                }
            ),
        ),
        (
            # raise ValueError if a required column is missing from the input TSV
            (
                "sample2",
                path.join("tests/test_data/create_cancan_tumor_tsv/missing_column/"),
                "config.yaml",
                path.join(test_data_dir, "nomenclature.yaml"),
            ),
            raises(ValueError),
            polars.DataFrame(),
        ),
    ],
)
def test_create_df(inputs, exception, want):
    with exception:
        got = Create_df(*inputs)
        assert_frame_equal(got, want)
