from contextlib import nullcontext
from os import path

import msgspec
from numpy import False_, float32, int32, str_
from polars import DataFrame
from polars.testing import assert_frame_equal
from pytest import mark, raises

from tsoppy.general.classes import (
    InPredNomenclature,
    MetricsOutputTsv,
    SmallVariantGenomeVcf,
    TmbTraceTsv,
    VariantsAnnotatedJson,
    WorkflowOutput,
)

# Define path to test data - cannot be absolute due to different paths locally and in CI
test_data_dir = "tests/test_data/general_classes"


def test_inprednomenclature_init():
    """Test loading the InPreD nomenclature."""

    with open(path.join(test_data_dir, "nomenclature.yaml")) as yaml_file:
        got = msgspec.yaml.decode(
            yaml_file.read(),
            type=InPredNomenclature,
        )

    assert got.format == "PPPyyyy-Ann-Sxz-Mll"
    assert len(got.sample_ID_elements) == 8
    assert got.sample_ID_elements[0].title == "project_code"
    assert got.sample_ID_elements[0].enum["IPD"] == "InPreD OUS"


@mark.parametrize(
    "sample_id, want",
    [
        (
            "IPD0001-D01-P01-A00",
            {
                "project": "IPD",
                "patient": "0001",
                "assay": "D01",
                "sample": "P",
                "preparation": "0",
                "replicate": "1",
                "material": "A",
                "tumor": "00",
            },
        ),
        (
            "IPH1170-RXX-p01-FXX",
            {
                "project": "IPH",
                "patient": "1170",
                "assay": "RXX",
                "sample": "p",
                "preparation": "0",
                "replicate": "1",
                "material": "F",
                "tumor": "XX",
            },
        ),
        (
            "IPD0001-D01-N00-BXX",
            {
                "project": "IPD",
                "patient": "0001",
                "assay": "D01",
                "sample": "N",
                "preparation": "0",
                "replicate": "0",
                "material": "B",
                "tumor": "XX",
            },
        ),
        ("sample1", None),
        ("IPD001-D01-T00-F08", None),
        ("IPD0001-D01-T00-F08-extra", None),
        ("IPD0001-D01-T00F08", None),
        ("IPD0001-E01-T00-F08", None),
        ("ipd0001-D01-T00-F08", None),
        ("ABC0001-D01-T00-F08", None),
        ("IPD0001-D03-T00-F08", None),
        ("IPD0001-R01-T00-F08", None),
        ("IPD0001-D99-T00-F08", None),
        ("IPD0001-D01-Z00-F08", None),
        ("IPD0001-D01-T00-Z08", None),
        ("IPD0001-D01-T00-F99", None),
        ("IPD00A1-D01-T00-F08", None),
        ("IPD0001-D01-TA0-F08", None),
        ("IPD0001-D01-T0A-F08", None),
    ],
)
def test_inprednomenclature_validate_sample_id(sample_id, want):
    """Test validation and parsing of InPreD sample IDs."""

    with open(path.join(test_data_dir, "nomenclature.yaml")) as yaml_file:
        nomenclature = msgspec.yaml.decode(
            yaml_file.read(),
            type=InPredNomenclature,
        )

    got = nomenclature.validate_sample_id(sample_id)

    assert got == want


@mark.parametrize(
    "sample_id, expected_warning",
    [
        (
            "sample1",
            "does not follow the InPreD sample ID structure",
        ),
        (
            "IPD0001-D03-T00-F08",
            "invalid code 'D03' for assay_type_code",
        ),
        (
            "ABC0001-D03-Z00-F99",
            "invalid code 'ABC' for project_code",
        ),
    ],
)
def test_inprednomenclature_validation_warning(sample_id, expected_warning, caplog):
    """Test that validation logs a warning and stops at the first error."""

    with open(path.join(test_data_dir, "nomenclature.yaml")) as yaml_file:
        nomenclature = msgspec.yaml.decode(
            yaml_file.read(),
            type=InPredNomenclature,
        )

    got = nomenclature.validate_sample_id(sample_id)

    assert got is None
    assert len(caplog.records) == 1
    assert caplog.records[0].levelname == "WARNING"
    assert expected_warning in caplog.records[0].message


@mark.parametrize(
    "inputs, exception, want",
    [
        (
            (
                "config.yaml",
                path.join(test_data_dir, "nomenclature.yaml"),
                path.join(test_data_dir, "dragen/standard"),
            ),
            nullcontext(),
            ("dragen_2.6.2.4", "sample1"),
        ),
        (
            (
                "config.yaml",
                path.join(test_data_dir, "nomenclature.yaml"),
                path.join(test_data_dir, "localapp/standard"),
            ),
            nullcontext(),
            ("localapp_ruo-2.2.0.12", "sample1"),
        ),
        (
            (
                "config.yaml",
                path.join(test_data_dir, "nomenclature.yaml"),
                path.join(test_data_dir, "localapp/non-existent"),
            ),
            raises(FileNotFoundError),
            ("", ""),
        ),
    ],
)
def test_workflowoutput_init(inputs, exception, want):
    with exception:
        got = WorkflowOutput(*inputs)
        assert got.workflow_id == want[0]
        assert got.sample_exists(want[1])


@mark.parametrize(
    "inputs, want",
    [
        (
            (
                "config.yaml",
                path.join(test_data_dir, "nomenclature.yaml"),
                path.join(test_data_dir, "dragen/standard"),
                "IPH0001-D01-P01-A00",
            ),
            {
                "project": "InPreD HUS",
                "patient": "0001",
                "nucleic_acid_input_type": "DNA",
                "assay_type": "TSO500 V1 DNA",
                "sample_type": "Primary tumor, naive",
                "library_preparation_attempt": "First try",
                "biological_replicate": "1",
                "sample_material": "Archived (FFPE)",
                "tumor_site": "Cancer origo incerta",
            },
        ),
        (
            (
                "config.yaml",
                path.join(test_data_dir, "nomenclature.yaml"),
                path.join(test_data_dir, "dragen/standard"),
                "sample1",
            ),
            None,
        ),
        (
            (
                "config.yaml",
                path.join(test_data_dir, "nomenclature.yaml"),
                path.join(test_data_dir, "dragen/standard"),
                "IPH0001-D03-P01-A00",
            ),
            None,
        ),
        (
            (
                "config.yaml",
                path.join(test_data_dir, "nomenclature.yaml"),
                path.join(test_data_dir, "dragen/standard"),
                "IPH0001-R03-P01-A00",
            ),
            {
                "project": "InPreD HUS",
                "patient": "0001",
                "nucleic_acid_input_type": "RNA",
                "assay_type": "TSO500 V1 RNA",
                "sample_type": "Primary tumor, naive",
                "library_preparation_attempt": "First try",
                "biological_replicate": "1",
                "sample_material": "Archived (FFPE)",
                "tumor_site": "Cancer origo incerta",
            },
        ),
    ],
)
def test_workflowoutput_sample_meta(inputs, want):
    got = WorkflowOutput(*inputs[:3])
    assert got.sample_meta(inputs[3]) == want


@mark.parametrize(
    "inputs, exception, want",
    [
        (
            (
                "config.yaml",
                path.join(test_data_dir, "nomenclature.yaml"),
                path.join(test_data_dir, "dragen/standard"),
                "sample1",
            ),
            nullcontext(),
            (
                "chr1",
                1000000,
                "A",
                int32(0),
                int32(700),
                int32(1),
                False_,
                float32(-1),
                str_("A/A"),
            ),
        ),
        (
            (
                "config.yaml",
                path.join(test_data_dir, "nomenclature.yaml"),
                path.join(test_data_dir, "localapp/standard"),
                "sample1",
            ),
            nullcontext(),
            (
                "chr1",
                1000000,
                "A",
                int32(0),
                int32(-1),
                int32(-1),
                False_,
                float32(0),
                str_("A/A"),
            ),
        ),
        (
            (
                "config.yaml",
                path.join(test_data_dir, "nomenclature.yaml"),
                path.join(test_data_dir, "dragen/non-existent"),
                "sample1",
            ),
            raises(FileNotFoundError),
            (
                None,
                None,
                None,
                None,
                None,
                None,
                None,
                None,
                None,
            ),
        ),
    ],
)
def test_smallvariantgenomevcf_create(inputs, exception, want):
    with exception:
        workflow_output = WorkflowOutput(*inputs[:3])
        got = SmallVariantGenomeVcf.create(workflow_output, inputs[3])
        got_variants = list(got.vcf)
        assert len(got_variants) == 1
        got_variant = got_variants[0]
        assert got_variant.CHROM == want[0]
        assert got_variant.POS == want[1]
        assert got_variant.REF == want[2]
        assert got_variant.gt_types[0] == want[3]
        assert got_variant.gt_ref_depths[0] == want[4]
        assert got_variant.gt_alt_depths[0] == want[5]
        assert got_variant.gt_phases[0] == want[6]
        assert got_variant.gt_quals[0] == want[7]
        assert got_variant.gt_bases[0] == want[8]


@mark.parametrize(
    "inputs, exception, want",
    [
        (
            (
                "config.yaml",
                path.join(test_data_dir, "nomenclature.yaml"),
                path.join(test_data_dir, "dragen/standard"),
                "sample2",
            ),
            nullcontext(),
            DataFrame(
                {
                    "variant_ID": [
                        "chr1:1000000:A>G",
                        "chr1:1000000:A>C",
                        "chr1:1200000:CTGAAAGAGC>GTGAAAGAGT",
                        "chr1:2000000:A>G",
                        "chr1:3000000:G>A",
                        "chr1:5000000:G>A",
                        "chr1:6000000:G>A",
                        "chr1:7000000:C>T",
                        "chr1:8000000:T>TC",
                        "chr1:9000000:CG>C",
                    ],
                    "variant_type": [
                        "SNV",
                        "SNV",
                        "MNV",
                        "SNV",
                        "SNV",
                        "SNV",
                        "SNV",
                        "SNV",
                        "insertion",
                        "deletion",
                    ],
                    "Illumina_variant_class": [
                        "VCF_filtered",
                        "Blacklist",
                        "Somatic",
                        "Germline_DB",
                        "VCF_filtered",
                        "Somatic",
                        "Germline_DB",
                        "Germline_Proxi",
                        "VCF_filtered",
                        "VCF_filtered",
                    ],
                    "overlapping_genes": [
                        ["SYN_GENE_A"],
                        ["GENE_4"],
                        ["SYN_GENE_X"],
                        ["SYN_GENE_A"],
                        ["SYN_GENE_B"],
                        ["SYN_GENE_B"],
                        ["SYN_GENE_C"],
                        ["SYN_GENE_D"],
                        ["SYN_GENE_E"],
                        ["SYN_GENE_F"],
                    ],
                    "AD": [
                        [189, 1, 0],
                        [177, 194, 0],
                        [244, 12, 0],
                        [419, 19, 0],
                        [0, 123, 0],
                        [0, 546, 0],
                        [0, 1243, 0],
                        [0, 186, 0],
                        [218, 26, 0],
                        [801, 6, 0],
                    ],
                    "DP": [190, 371, 256, 438, 123, 546, 1243, 186, 244, 807],
                    "AF": [
                        [0.0054, 0.0],
                        [0.5064, 0.0],
                        [0.042, 0.0],
                        [0.0434, 0.0],
                        [0.0150, 0.0],
                        [0.7738, 0.0],
                        [0.4788, 0.0],
                        [1.0, 0.0],
                        [0.0864, 0.0],
                        [0.0079, 0.0],
                    ],
                }
            ),
        ),
        (
            (
                "config.yaml",
                path.join(test_data_dir, "nomenclature.yaml"),
                path.join(test_data_dir, "localapp/standard"),
                "sample2",
            ),
            nullcontext(),
            DataFrame(
                {
                    "variant_ID": [
                        "chr1:1000000:A>G",
                        "chr1:1000000:A>C",
                        "chr1:1200000:CTGAAAGAGC>GTGAAAGAGT",
                        "chr1:2000000:A>G",
                        "chr1:3000000:G>A",
                        "chr1:5000000:G>A",
                        "chr1:6000000:G>A",
                        "chr1:7000000:C>T",
                        "chr1:8000000:T>TC",
                        "chr1:9000000:CG>C",
                    ],
                    "variant_type": [
                        "SNV",
                        "SNV",
                        "MNV",
                        "SNV",
                        "SNV",
                        "SNV",
                        "SNV",
                        "SNV",
                        "insertion",
                        "deletion",
                    ],
                    "Illumina_variant_class": [
                        "VCF_filtered",
                        "Blacklist",
                        "Somatic",
                        "Germline_DB",
                        "VCF_filtered",
                        "Somatic",
                        "Germline_DB",
                        "Germline_Proxi",
                        "VCF_filtered",
                        "VCF_filtered",
                    ],
                    "overlapping_genes": [
                        ["SYN_GENE_A"],
                        ["GENE_4"],
                        ["SYN_GENE_X"],
                        ["SYN_GENE_A"],
                        ["SYN_GENE_B"],
                        ["SYN_GENE_B"],
                        ["SYN_GENE_C"],
                        ["SYN_GENE_D"],
                        ["SYN_GENE_E"],
                        ["SYN_GENE_F"],
                    ],
                    "AD": [
                        [189, 1],
                        [177, 194],
                        [244, 12],
                        [419, 19],
                        [0, 123],
                        [0, 546],
                        [0, 1243],
                        [0, 186],
                        [218, 26],
                        [801, 6],
                    ],
                    "DP": [190, 371, 256, 438, 123, 546, 1243, 186, 244, 807],
                    "AF": [
                        0.0054,
                        0.5064,
                        0.042,
                        0.0434,
                        0.0150,
                        0.7738,
                        0.4788,
                        1.0,
                        0.0864,
                        0.0079,
                    ],
                }
            ),
        ),
    ],
)
def test_smallvariantgenomevcf_merge(inputs, exception, want):
    with exception:
        workflow_output = WorkflowOutput(*inputs[:3])
        vcf_obj = SmallVariantGenomeVcf.create(workflow_output, inputs[3])
        _ = vcf_obj.merge(workflow_output)
        assert_frame_equal(left=vcf_obj.merged_table, right=want, check_dtypes=False)


@mark.parametrize(
    "inputs, exception, want",
    [
        (
            (
                "config.yaml",
                path.join(test_data_dir, "nomenclature.yaml"),
                path.join(test_data_dir, "dragen/standard"),
                "sample1",
            ),
            nullcontext(),
            DataFrame(
                {
                    "Chromosome": ["chr1"],
                    "Position": [1000000],
                    "RefCall": ["A"],
                    "AltCall": ["T"],
                    "VAF": [0.5],
                    "Depth": [550],
                    "CytoBand": ["1p1.1"],
                    "GeneName": ["GEN1"],
                    "VariantType": ["SNV"],
                    "CosmicIDs": ["COSM0001;COSM0002"],
                    "MaxCosmicCount": [2],
                    "ClinVarIDs": ["RCV0001.1"],
                    "ClinVarSignificance": ["not provided"],
                    "AlleleCountsGnomadExome": [100],
                    "AlleleCountsGnomadGenome": [100],
                    "AlleleCounts1000Genomes": [30],
                    "MaxDatabaseAlleleCounts": [100],
                    "GermlineFilterDatabase": [True],
                    "GermlineFilterProxi": [False],
                    "Nonsynonymous": [True],
                    "withinValidTmbRegion": [True],
                    "IncludedInTMBNumerator": [False],
                    "Status": ["Germline_DB"],
                    "ProteinChange": ["NP_001.2:p.(Ala1Ile)"],
                    "CDSChange": ["NM_000001.1:c.100A>T"],
                    "Exons": ["1/2"],
                    "Consequence": ["missense_variant"],
                }
            ),
        ),
        (
            (
                "config.yaml",
                path.join(test_data_dir, "nomenclature.yaml"),
                path.join(test_data_dir, "localapp/standard"),
                "sample1",
            ),
            nullcontext(),
            DataFrame(
                {
                    "Chromosome": ["chr1"],
                    "Position": [1000000],
                    "RefCall": ["A"],
                    "AltCall": ["T"],
                    "VAF": [0.5],
                    "Depth": [600],
                    "CytoBand": ["1p1.1"],
                    "GeneName": ["GEN1"],
                    "VariantType": ["SNV"],
                    "CosmicIDs": ["COSM0001;COSM0002"],
                    "MaxCosmicCount": [2],
                    "AlleleCountsGnomadExome": [100],
                    "AlleleCountsGnomadGenome": [100],
                    "AlleleCounts1000Genomes": [30],
                    "MaxDatabaseAlleleCounts": [100],
                    "GermlineFilterDatabase": [True],
                    "GermlineFilterProxi": [False],
                    "CodingVariant": [True],
                    "Nonsynonymous": [True],
                    "IncludedInTMBNumerator": [False],
                }
            ),
        ),
        (
            (
                "config.yaml",
                path.join(test_data_dir, "nomenclature.yaml"),
                path.join(test_data_dir, "dragen/non-existent"),
                "sample1",
            ),
            raises(FileNotFoundError),
            None,
        ),
    ],
)
def test_tmbtracetsv_create(inputs, exception, want):
    with exception:
        workflow_output = WorkflowOutput(*inputs[:3])
        got = TmbTraceTsv.create(workflow_output, inputs[3])
        assert got.table.equals(want)


@mark.parametrize(
    "inputs, exception, want",
    [
        (
            (
                "config.yaml",
                path.join(test_data_dir, "nomenclature.yaml"),
                path.join(test_data_dir, "dragen/standard"),
                "sample1",
            ),
            nullcontext(),
            {"id": "sample1"},
        ),
        (
            (
                "config.yaml",
                path.join(test_data_dir, "nomenclature.yaml"),
                path.join(test_data_dir, "localapp/standard"),
                "sample1",
            ),
            nullcontext(),
            {"id": "sample1"},
        ),
        (
            (
                "config.yaml",
                path.join(test_data_dir, "nomenclature.yaml"),
                path.join(test_data_dir, "dragen/non-existent"),
                "sample1",
            ),
            raises(FileNotFoundError),
            None,
        ),
    ],
)
def test_variantsannotatedjson_create(inputs, exception, want):
    with exception:
        workflow_output = WorkflowOutput(*inputs[:3])
        got = VariantsAnnotatedJson.create(workflow_output, inputs[3])
        assert got.data == want


@mark.parametrize(
    "inputs, exception, want",
    [
        (
            (
                "config.yaml",
                path.join(test_data_dir, "nomenclature.yaml"),
                path.join(test_data_dir, "dragen/standard"),
            ),
            nullcontext(),
            (
                "dragen_2.6.2.4",
                path.join(
                    test_data_dir,
                    "dragen/standard/Logs_Intermediates/"
                    "MetricsOutput/MetricsOutput.tsv",
                ),
            ),
        ),
        (
            (
                "config.yaml",
                path.join(test_data_dir, "nomenclature.yaml"),
                path.join(test_data_dir, "localapp/standard"),
            ),
            nullcontext(),
            (
                "localapp_ruo-2.2.0.12",
                path.join(
                    test_data_dir,
                    "localapp/standard/Logs_Intermediates/"
                    "MetricsOutput/MetricsOutput.tsv",
                ),
            ),
        ),
    ],
)
def test_metricsoutputtsv_create(inputs, exception, want):
    with exception:
        workflow_output = WorkflowOutput(*inputs)
        got = MetricsOutputTsv.create(workflow_output)

        assert got.workflow_id == want[0]
        assert str(got.path) == want[1]
        assert "Header" in got.sections
