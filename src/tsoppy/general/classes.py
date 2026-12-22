import gzip
import logging
import os
import re
from pathlib import Path

import cyvcf2
import msgspec
import polars

from tsoppy.general.file_parser import Parse_section_csv, Parse_section_tsv

# Use logger that was set up in CLI
logger = logging.getLogger(__name__)


class WorkflowConfig(msgspec.Struct):
    """Config class for workflow output file path format strings.

    Attributes:
        all_fusions_csv: Paths to all fusions csv (dict[str, str])
        cnv_vcf_gz: Paths to cnv vcf gz (dict[str, str])
        copy_number_variants_vcf: Paths to copy number variants vcf (dict[str, str])
        fold_change_tsv: Paths to fold change tsv (dict[str, str])
        metrics_output_tsv: Paths to metrics output tsv (dict[str, str])
        normalized_bin_count_tsv: Paths to normalized bin count tsv (dict[str, str])
        rna_splice_variant_calling_tsv: Paths to RNA splice variant calling tsv (dict[str, str])
        samplesheet: Paths to samplesheet (dict[str, str])
        small_variant_genome_vcf: Paths to small variant genome vcf (dict[str, str])
        target_counts_gz: Paths to target counts gz (dict[str, str])
        tmb_trace_tsv: Paths to tmb trace tsv (dict[str, str])
        tn_tsv_gz: Paths to tv tsv gz (dict[str, str])
        variants_annotated_json: Paths to variants annotated json (dict[str, str])
        combined_variant_output_tsv: Paths to combined variant output tsv (dict[str, str])
    """

    all_fusions_csv: dict[str, str]
    cnv_vcf_gz: dict[str, str]
    copy_number_variants_vcf: dict[str, str]
    fold_change_tsv: dict[str, str]
    metrics_output_tsv: dict[str, str]
    normalized_bin_count_tsv: dict[str, str]
    rna_splice_variant_calling_tsv: dict[str, str]
    samplesheet: dict[str, str]
    small_variant_genome_vcf: dict[str, str]
    target_counts_gz: dict[str, str]
    tmb_trace_tsv: dict[str, str]
    tn_tsv_gz: dict[str, str]
    variants_annotated_json: dict[str, str]
    combined_variant_output_tsv: dict[str, str]

    def __eq__(self, other):
        """Assess if two instances of this class are equal."""
        if not isinstance(other, WorkflowConfig):
            return False
        attr_to_compare = [
            "all_fusions_csv",
            "cnv_vcf_gz",
            "copy_number_variants_vcf",
            "fold_change_tsv",
            "metrics_output_tsv",
            "normalized_bin_count_tsv",
            "rna_splice_variant_calling_tsv",
            "samplesheet",
            "small_variant_genome_vcf",
            "target_counts_gz",
            "tmb_trace_tsv",
            "tn_tsv_gz",
            "variants_annotated_json",
            "combined_variant_output_tsv",
        ]
        return all(vars(self).get(k) == vars(other).get(k) for k in attr_to_compare)


class InPredNomenclatureCode(msgspec.Struct):
    """Represent an individual element of the InPreD sample ID nomenclature.

    The class provides methods for validating individual codes against
    their allowed values, and translating codes into their corresponding
    descriptions. Both flat and nested enums are supported. If no enum
    is defined, the original code is returned when translating.

    Attributes:
        title: Name of the nomenclature element (str).
        format_substring: Substring representing the element in the sample ID format (str).
        type: Type of the nomenclature element (str).
        enum: Mapping of allowed codes to their descriptions, could be organised into nested categories. None if no enumeration is defined (dict[str, str | dict[str, str]] | None).
    """

    title: str
    format_substring: str
    type: str
    enum: dict[str, str | dict[str, str]] | None = None

    def __eq__(self, other: object) -> bool:
        """Assess if two instances of this class are equal."""
        if not isinstance(other, InPredNomenclatureCode):
            return False

        return (
            self.title == other.title
            and self.format_substring == other.format_substring
            and self.type == other.type
            and self.enum == other.enum
        )

    def is_valid_code(self, code: str) -> bool:
        """Check whether a code is allowed by the enum."""

        if self.enum is None:
            return True

        for key, value in self.enum.items():
            if isinstance(value, dict):
                if code in value:
                    return True
            elif code == key:
                return True
        return False

    def translate_code(self, code: str) -> str:
        """Translate a code into its nomenclature description."""

        if self.enum is None:
            return code

        for key, value in self.enum.items():
            if isinstance(value, dict):
                if code in value:
                    return value[code]
            elif code == key:
                return value

        return code


class InPredNomenclature(msgspec.Struct):
    """Class for InPreD nomenclature.

    Attributes:
        format: Sample ID format (str).
        regex_python: Regex pattern to parse sample IDs (str).
        sample_id_elements: List of nomenclature code elements (list[InPredNomenclatureCode]).
    """

    format: str
    regex_python: str
    sample_id_elements: list[InPredNomenclatureCode]

    def __eq__(self, other: object) -> bool:
        """Assess if two instances of this class are equal."""
        if not isinstance(other, InPredNomenclature):
            return False

        return (
            self.format == other.format
            and self.regex_python == other.regex_python
            and self.sample_id_elements == other.sample_id_elements
        )

    def validate_sample_id(self, sample_id: str) -> dict[str, str] | None:
        """Validate and parse an InPreD sample ID.

        Validate the sample ID structure using the nomenclature regex,
        then validate each component against its allowed codes.

        Returns:
            Dictionary of sample ID components if valid.
            None if validation fails, with a warning logged for the first encountered error.

        """

        # Step 1: Structural validation
        match = re.fullmatch(self.regex_python, sample_id)

        if not match:
            logger.warning(
                f"Sample {sample_id} does not follow the InPreD sample ID structure."
            )
            return None

        components = match.groupdict()

        # Step 2: Code validation
        for element in self.sample_id_elements:
            code = components[element.title]

            if not element.is_valid_code(code):
                logger.warning(
                    f"Sample {sample_id}: invalid code '{code}' for {element.title}."
                )
                return None

        return components


class WorkflowOutput:
    """Base class for outputs produced by different workflows (e.g. dragen/localapp).

    Attributes:
        config: Configuration (WorkflowConfig)
        nomenclature: InPred nomenclature (InPredNomenclature)
        root: Root path (Path)
        samples: Data section of samplesheet (polars.DataFrame)
        workflow_type: Detected workflow type (str)
        workflow_version: Detected workflow version (str)
    """

    INPUT_TYPE_MAPPING = {
        "D": "DNA",
        "R": "RNA",
    }

    def __init__(
        self,
        config_yaml: str | Path,
        inpred_nomenclature: str | Path,
        root_path: str | Path,
    ):
        """Initialize WorkflowOutput."""
        self.root = Path(root_path)
        with open(config_yaml, "r") as yaml_file:
            self.config = msgspec.yaml.decode(yaml_file.read(), type=WorkflowConfig)
        with open(inpred_nomenclature, "r") as yaml_file:
            self.nomenclature = msgspec.yaml.decode(
                yaml_file.read(), type=InPredNomenclature
            )

        self._detect_type_and_version()
        self._parse_samples()

    def __eq__(self, other):
        """Assess if two instances of this class are equal."""
        if not isinstance(other, WorkflowOutput):
            return False
        if self.config != other.config:
            return False
        if self.samples.equals(other.samples):
            return False
        attr_to_compare = ["root", "workflow_type", "workflow_version"]
        return all(vars(self).get(k) == vars(other).get(k) for k in attr_to_compare)

    def _detect_type_and_version(self):
        """Detect which workflow type and version is present based on information in MetricsOutput.tsv."""

        # Get all values for MetricsOutput.tsv paths and check if they are the same
        info_src = list(self.config.metrics_output_tsv.values())
        if len(set(info_src)) != 1:
            logger.error(
                f"Got {info_src} but need exactly one file to detect workflow id."
            )
            raise ValueError

        # Parse MetricsOutput.tsv
        headers, sections = Parse_section_tsv(
            os.path.join(self.root, info_src[0]), ["Header"]
        )

        # Check if DRAGEN is part of the header and assume the data is localapp if not
        if "DRAGEN" in headers[0]:
            self.workflow_type = "dragen"
        else:
            self.workflow_type = "localapp"

        # Set workflow version from Header section
        self.workflow_version = sections["Header"].item(
            row=0, column="Workflow Version"
        )

    def _parse_samples(self):
        """Parse samples from samplesheet."""
        samplesheet_path = os.path.join(
            self.root, self.config.samplesheet[self.workflow_id]
        )

        # Parse SampleSheet.csv
        _, sections = Parse_section_csv(samplesheet_path, [])

        # Find and check that there is only one Data section present
        data_sections = [section for section in list(sections) if "Data" in section]
        if len(data_sections) != 1:
            logger.error(
                f"Expected one data section in samplesheet {samplesheet_path} - got {len(data_sections)}."
            )
            raise KeyError

        # Ensure that the table contains a Sample_ID column
        if "Sample_ID" not in sections[data_sections[0]]:
            logger.error(
                f"Sample_ID column is missing from samplesheet {samplesheet_path}."
            )
            raise KeyError

        # Store the complete table
        self.samples = sections[data_sections[0]]

    def _translate_code(self, element_title: str, code: str) -> str:
        """Translate a sample ID component into its description."""

        for element in self.nomenclature.sample_id_elements:
            if element.title == element_title:
                return element.translate_code(code)

        raise KeyError(f"Unknown nomenclature element: {element_title}")

    def sample_exists(self, sample_id: str) -> bool:
        """Check if sample exists."""
        return sample_id in self.sample_list

    @property
    def sample_list(self) -> list[str]:
        """Return all samples present in sample sheet."""
        return self.samples["Sample_ID"].to_list()

    @property
    def pair_id_list(self) -> list[str]:
        """Return all Pair_ID present in samplesheet, use Sample_ID if Pair_ID not present."""
        if "Pair_ID" in self.samples.columns:
            return (
                self.samples["Pair_ID"]
                .unique(maintain_order=True)
                .drop_nulls()
                .to_list()
            )
        logger.warning(
            "Pair_ID column is missing from samplesheet, using Sample_ID instead."
        )
        return self.sample_list

    def sample_meta(self, sample_id: str) -> dict[str, str] | None:
        """Validate a sample ID and return its metadata.

        Parse the sample ID using the InPreD nomenclature and
        translate the extracted codes into their corresponding descriptions.

        Returns:
           Dictionary containing sample metadata if the sample ID is valid.
           None if validation fails.

        """

        components = self.nomenclature.validate_sample_id(sample_id)

        if components is None:
            return None

        return {
            "project": self._translate_code("project_code", components["project_code"]),
            "patient": components["patient_code"],
            "nucleic_acid_input_type": self.INPUT_TYPE_MAPPING[
                components["assay_type_code"][0]
            ],
            "assay_type": self._translate_code(
                "assay_type_code", components["assay_type_code"]
            ),
            "sample_type": self._translate_code(
                "sample_type_code", components["sample_type_code"]
            ),
            "library_preparation_attempt": self._translate_code(
                "library_preparation_attempt", components["library_preparation_attempt"]
            ),
            "biological_replicate": components["biological_replicate"],
            "sample_material": self._translate_code(
                "sample_material", components["sample_material"]
            ),
            "tumor_site": self._translate_code("tumor_site", components["tumor_site"]),
        }

    @property
    def workflow_id(self) -> str:
        """Return combined string for workflow type and version."""
        return f"{self.workflow_type}_{self.workflow_version}"


class SmallVariantGenomeVcf(WorkflowOutput):
    """Input class for small variant genome VCF files produced by different workflows.

    Attributes:
        header_rex: Regex to parse top level key value pairs in VCF object header (str)
        header_subrex: Regex to parse sub level key value pairs in VCF object header (str)
        path: Path to vcf (Path)
        sample_id: Sample identifier (str)
        vcf: Parsed VCF object (cyvcf2.VCF)
        merged_table: Merged small variant data (polars.DataFrame)
    """

    # Define regex patterns for parsing VCF header lines and storing in a dictionary
    header_dict = {}
    # Top level Regex (i.e. '##key=value')
    header_rex = r"##(?P<key>\w+)=(?P<value>.+)"
    # Sub level Regex (parsing the top-level "value" field)
    header_subrex = r"(\w+)=([\w\d]+|\".+\")?"

    def __init__(
        self,
        config_yaml: str | Path,
        inpred_nomenclature: str | Path,
        root_path: str | Path,
        sample_id: str,
    ):
        """Initialize SmallVariantGenomeVcf"""
        super().__init__(config_yaml, inpred_nomenclature, root_path)
        self.sample_id = sample_id
        self._parse()

    @classmethod
    def create(cls, workflow_output: WorkflowOutput, sample_id: str):
        """Create SmallVariantGenomeVcf from existing WorkflowOutput"""
        if not workflow_output.sample_exists(sample_id):
            logger.error(f"Sample {sample_id} does not exist")
            raise ValueError
        else:
            obj = cls.__new__(cls)
            obj.__dict__.update(workflow_output.__dict__)
            obj.sample_id = sample_id
            obj._parse()
            return obj

    def merge(
        self,
        workflow_output: WorkflowOutput,
        output_path: str | Path | None = None,
    ) -> None | polars.DataFrame:
        """Merge VCF enriched with TMB and Nirvana annotations and either save to file or return polars dataframe."""

        tmb_obj = TmbTraceTsv.create(workflow_output, self.sample_id)
        json_obj = VariantsAnnotatedJson.create(workflow_output, self.sample_id)

        # Write to output path if specified, otherwise return merged table as polars dataframe
        if output_path:
            self._write_vcf(tmb_obj, json_obj, output_path)
        else:
            self.merged_table = self._to_dataframe(tmb_obj, json_obj)
            return self.merged_table

    def _write_vcf(
        self,
        tmb_obj: TmbTraceTsv,
        json_obj: VariantsAnnotatedJson,
        output_path: str | Path,
    ):
        """Write a merged VCF with TMB and Nirvana annotations."""

        # Specify new INFO fields to be added to the VCF header
        info_headers = (
            {
                "ID": "variant_ID",
                "Number": "1",
                "Type": "String",
                "Description": "Variant identifier, composed of CHROM, POS, REF and ALT fields",
            },
            {
                "ID": "variant_type",
                "Number": "1",
                "Type": "String",
                "Description": "Type of genomic change: 'MNV', 'SNV', 'insertion', 'deletion' or 'indel'",
            },
            {
                "ID": "overlapping_genes",
                "Number": ".",
                "Type": "String",
                "Description": "List of genes overlapping the variant site, as reported by Nirvana in form of HGNC gene symbols",
            },
            {
                "ID": "Illumina_variant_class",
                "Number": "1",
                "Type": "String",
                "Description": "Variant classification provided by initial Illumina pipeline analysis: 'Germline_DB', 'Germline_Proxi', 'Somatic', 'Blacklist', 'VCF_filtered'",
            },
        )

        for info in info_headers:
            self.vcf.add_info_to_header(info)

        # Create dictionaries for TMB and Nirvana annotations for mapping overlaps
        tmb_by_variant = tmb_obj.variant_dict
        tmb_df = tmb_obj.class_table
        json_by_variant = json_obj.variant_dict

        # Ensure output path is a Path object for cyvcf2.Writer
        out_path = Path(output_path)
        writer = cyvcf2.Writer(out_path, self.vcf)
        for variant in self.vcf:
            # Skip variants with no alternate allele or only <NON_REF> alternate allele
            if not variant.ALT or variant.ALT == ["<NON_REF>"]:
                continue

            # Generate variant ID and add annotations to INFO fields
            variant_id = get_variant_id(
                variant.CHROM, variant.POS, variant.REF, variant.ALT[0]
            )
            variant.INFO["variant_ID"] = variant_id

            # Get variant type and overlapping genes from Nirvana annotations
            variant_type, genes = (
                json_by_variant[variant_id]
                if variant_id in json_by_variant
                else ("", [])
            )
            variant.INFO["variant_type"] = variant_type
            variant.INFO["overlapping_genes"] = ",".join(genes)

            # Determine Illumina variant class based on TMB annotations and VCF filter status
            if variant_id in tmb_by_variant:
                variant_class = (
                    tmb_df.filter(polars.col("Variant_ID") == variant_id)
                    .select("Class")
                    .item()
                )
            elif variant.FILTER == "excluded_regions" or variant.FILTER == "Blacklist":
                variant_class = "Blacklist"
            else:
                variant_class = "VCF_filtered"

            variant.INFO["Illumina_variant_class"] = variant_class

            writer.write_record(variant)

        writer.close()
        self.vcf.close()
        logger.info(f"Merged VCF file saved to '{out_path}'")

    def _to_dataframe(
        self, tmb_obj: TmbTraceTsv, json_obj: VariantsAnnotatedJson
    ) -> polars.DataFrame:
        """Return merged variant data as a Polars dataframe."""

        # Create dictionary for storing variant information from VCF, TMB, and Nirvana annotations, to be converted to a Polars dataframe
        json_by_variant = json_obj.variant_dict
        var_stats = ["AD", "DP", "AF" if self.workflow_type == "dragen" else "VF"]
        cols = (
            ["variant_ID", "variant_type", "overlapping_genes"] + var_stats + ["filter"]
        )
        var_dict = {c: [] for c in cols}

        # Iterate over variants in the VCF file
        for variant in self.vcf:
            # Skip variants with no alternate allele or only <NON_REF> alternate allele
            if not variant.ALT or variant.ALT == ["<NON_REF>"]:
                continue

            # Generate variant ID and add annotations to INFO fields
            variant_id = get_variant_id(
                variant.CHROM, variant.POS, variant.REF, variant.ALT[0]
            )

            # Get variant type and overlapping genes from Nirvana annotations
            variant_type, genes = (
                json_by_variant[variant_id]
                if variant_id in json_by_variant
                else ("", [])
            )

            # Add variant information to the dictionary for conversion to Polars dataframe
            var_dict["variant_ID"].append(variant_id)
            var_dict["variant_type"].append(variant_type)
            var_dict["overlapping_genes"].append(genes)
            var_dict["filter"].append(variant.FILTER)
            for stat in var_stats:
                var_dict[stat].append(variant.format(stat)[0])

        # Convert raw variant information dictionary to a Polars dataframe
        df = polars.DataFrame(data=var_dict)

        # Check for single-element list columns (e.g. DP-column), remove list structure if found
        explode_cols = [
            name
            for name, dtype in df.schema.items()
            if isinstance(dtype, polars.Array) and dtype.shape == (1,)
        ]
        if explode_cols:
            df = df.explode(explode_cols, empty_as_null=True)

        # Join the VCF dataframe with the TMB class table on variant_ID
        joined_df = df.join(
            tmb_obj.class_table,
            left_on="variant_ID",
            right_on="Variant_ID",
            how="left",
            maintain_order="left",
        )

        # Define the column order for the final merged dataframe
        col_order = [
            "variant_ID",
            "variant_type",
            "Illumina_variant_class",
            "overlapping_genes",
        ] + var_stats

        if self.workflow_type == "dragen":
            full_df = (
                # Fill null entries in 'filter' column with TMB class (all VCF PASS-variants)
                joined_df.with_columns(
                    polars.col("filter")
                    .fill_null(polars.col("Class"))
                    # Replace 'excluded_regions' with 'Blacklist'
                    .replace({"excluded_regions": "Blacklist"}),
                )
                # Replace any remaining filters with 'VCF_filtered'
                .with_columns(
                    polars.when(polars.col("filter").str.contains(r"^[a-z]"))
                    .then(polars.lit("VCF_filtered"))
                    .otherwise(polars.col("filter"))
                    .alias("Illumina_variant_class")
                )
                .select(col_order)
            )
        else:
            full_df = (
                # Save 'Blacklist' and 'VCF_filtered' in the 'filter' column
                joined_df.with_columns(
                    polars.when(polars.col("filter") == "Blacklist")
                    .then(polars.lit("Blacklist"))
                    .when(polars.col("filter").is_not_null())
                    .then(polars.lit("VCF_filtered"))
                    .otherwise(polars.col("filter"))
                    .alias("filter")
                )
                # Replace null-values in 'filter' column with TMB class (all VCF PASS-variants) and rename column
                .with_columns(polars.col("filter").fill_null(polars.col("Class")))
                .rename({"filter": "Illumina_variant_class"})
                .select(col_order)
                # Rename VF to AF for consistency with dragen output
                .rename({"VF": "AF"})
            )

        return full_df

    def _parse(self):
        """Parse the small variant genome VCF file"""
        fmt = self.config.small_variant_genome_vcf[self.workflow_id]
        self.path = Path(
            os.path.join(self.root, fmt.format(self.sample_id, self.sample_id))
        )
        if not self.path.is_file():
            logger.error(
                f"Small variant genome VCF missing: File {self.path} does not exist."
            )
            raise FileNotFoundError
        self.vcf = cyvcf2.VCF(self.path)
        self._parse_header()

    def _parse_header(self):
        """Parse VCF header into dict"""
        for match in re.finditer(self.header_rex, self.vcf.raw_header):
            # Use named capture groups to split line into key and value (i.e. '##key=value')
            key = match.groupdict()["key"]
            value = match.groupdict()["value"]

            # Handle command line arguments separately, as they can occur multiple times (specific for LocalApp as for now).
            if key.lower().endswith("_cmdline"):
                # Store multiple command line arguments as a list
                self.header_dict.setdefault(key, []).append(value)
                continue

            # Check if value contains additional key value pairs in the 'value' field (i.e. '##key=<subkey1=subvalue1,subkey2=subvalue2,...>')
            if not bool(re.search(self.header_subrex, value)):
                self.header_dict[key] = value
            else:
                # Parse each 'key=value' pair into dict (e.g {'ID': 'DP', 'Number': '1', 'Type': 'Integer', 'Description': 'Approximate read depth'})
                item = dict()
                for match2 in re.finditer(self.header_subrex, value):
                    g = match2.groups()
                    item[g[0]] = g[1]

                # Use ID value as subkey if it exists, else store the key value pairs in a list under the top level key
                if "ID" not in item:
                    if key not in self.header_dict:
                        self.header_dict[key] = list()
                    self.header_dict[key].append(item)
                else:
                    if key not in self.header_dict:
                        self.header_dict[key] = dict()
                    subkey = item.pop("ID")
                    self.header_dict[key][subkey] = item


class CombinedVariantOutputTsv(WorkflowOutput):
    """Input class for a combined variant output TSV file produced by a workflow.

    Attributes:
        path: Path to the combined variant output TSV (Path)
        pair_id: Pair identifier used in the path (str)
        headers: Header lines at the top of the combined variant output TSV (list[str])
        sections: Parsed sections of the combined variant output TSV file (dict[str, polars.DataFrame])
    """

    # Section names that are key-value pairs:
    KEY_VALUE_SECTIONS = ["TMB", "MSI", "GIS", "Analysis Details"]

    def __init__(self, config_yaml, inpred_nomenclature, root_path, pair_id: str):
        super().__init__(config_yaml, inpred_nomenclature, root_path)
        self.pair_id = pair_id
        self._parse()

    @classmethod
    def create(cls, workflow_output: WorkflowOutput, pair_id: str):
        """Create CombinedVariantOutputTsv from an existing WorkflowOutput."""
        if pair_id not in workflow_output.pair_id_list:
            logger.error(f"Pair {pair_id} does not exist")
            raise ValueError
        obj = cls.__new__(cls)
        obj.__dict__.update(workflow_output.__dict__)
        obj.pair_id = pair_id
        obj._parse()
        return obj

    def _parse(self):
        """Parse the combined variant output TSV for this pair."""
        fmt = self.config.combined_variant_output_tsv[self.workflow_id]
        self.path = Path(
            os.path.join(self.root, fmt.format(self.pair_id, self.pair_id))
        )
        if not self.path.is_file():
            logger.error(
                f"Combined variant output TSV missing for {self.pair_id}: "
                f"File {self.path} does not exist."
            )
            raise FileNotFoundError
        self.headers, self.sections = Parse_section_tsv(
            str(self.path), self.KEY_VALUE_SECTIONS
        )


class TmbTraceTsv(WorkflowOutput):
    """Input class for TMB trace files produced by different workflows.

    Attributes:
        class_table: Two-column table with Variant ID and Illumina variant class (polars.DataFrame)
        ext_table: normalized parsed rows of the TMB trace file, extended with variant id column (polars.DataFrame)
        path: Path to vcf (Path)
        sample_id: Sample identifier (str)
        table: Parsed rows of the TMB trace file (polars.DataFrame)
        variant_dict: Variant ID mapped to parsed table (dict)
    """

    def __init__(
        self,
        config_yaml: str | Path,
        inpred_nomenclature: str | Path,
        root_path: str | Path,
        sample_id: str,
    ):
        """Initialize TmTraceTsv."""
        super().__init__(config_yaml, inpred_nomenclature, root_path)
        self.sample_id = sample_id
        self._parse()

    @classmethod
    def create(cls, workflow_output: WorkflowOutput, sample_id: str):
        """Create TmbTraceTsv from existing WorkflowOutput."""
        if not workflow_output.sample_exists(sample_id):
            logger.error(f"Sample {sample_id} does not exist")
            raise ValueError
        else:
            obj = cls.__new__(cls)
            obj.__dict__.update(workflow_output.__dict__)
            obj.sample_id = sample_id
            obj._parse()
            return obj

    def _parse(self):
        """Parse the TMB trace tsv."""
        fmt = self.config.tmb_trace_tsv[self.workflow_id]
        self.path = Path(
            os.path.join(self.root, fmt.format(self.sample_id, self.sample_id))
        )
        if not self.path.is_file():
            logger.error(
                f"TMB trace TSV missing for {self.sample_id}: "
                f"File {self.path} does not exist."
            )
            raise FileNotFoundError
        self.table = polars.read_csv(self.path, separator="\t")
        self.ext_table = self._extend_table()
        self.class_table = self.ext_table.select(["Variant_ID", "Status"]).rename(
            {"Status": "Class"}
        )
        self.variant_dict = {
            get_variant_id(
                row["Chromosome"], row["Position"], row["RefCall"], row["AltCall"]
            ): row
            for row in self.table.iter_rows(named=True)
        }

    def _extend_table(self):
        """Extend the TMB TSV table with a Variant ID column comprising a concatenated string of the 'Chromosome', 'Position', 'RefCall', and 'AltCall' columns."""
        tmb_df = self.table.with_columns(
            (
                polars.concat_str(["Chromosome", "Position", "RefCall"], separator=":")
                + polars.lit(">")
                + polars.col("AltCall").cast(polars.String)
            ).alias("Variant_ID")
        )
        # Determine Illumina variant class based on workflow type and TMB annotations
        if self.workflow_type == "localapp":
            tmb_df = tmb_df.with_columns(
                polars.when(polars.col("GermlineFilterDatabase"))
                .then(polars.lit("Germline_DB"))
                .when(polars.col("GermlineFilterProxi"))
                .then(polars.lit("Germline_Proxi"))
                .otherwise(polars.lit("Somatic"))
                .alias("Status")
            )
        return tmb_df


class VariantsAnnotatedJson(WorkflowOutput):
    """Input class for annotated JSON files produced by different workflows.

    Attributes:
        path: Path to vcf (Path)
        data: Parsed JSON data (dict)
        sample_id: Sample identifier (str)
        variant_dict: Variant ID mapped to type and overlapping genes (dict)
    """

    def __init__(
        self,
        config_yaml: str | Path,
        inpred_nomenclature: str | Path,
        root_path: str | Path,
        sample_id: str,
    ):
        """Initialize VariantsAnnotatedJson."""
        super().__init__(config_yaml, inpred_nomenclature, root_path)
        self.sample_id = sample_id
        self._parse()

    @classmethod
    def create(cls, workflow_output: WorkflowOutput, sample_id: str):
        """Create VariantsAnnotatedJson from existing WorkflowOutput."""
        if not workflow_output.sample_exists(sample_id):
            logger.error(f"Sample {sample_id} does not exist")
            raise ValueError
        else:
            obj = cls.__new__(cls)
            obj.__dict__.update(workflow_output.__dict__)
            obj.sample_id = sample_id
            obj._parse()
            return obj

    def _parse(self):
        """Parse the variants annotated JSON file"""
        fmt = self.config.variants_annotated_json[self.workflow_id]
        self.path = Path(
            os.path.join(self.root, fmt.format(self.sample_id, self.sample_id))
        )
        if not self.path.is_file():
            logger.error(
                f"Variants annotated JSON missing for {self.sample_id}: "
                f"File {self.path} does not exist."
            )
            raise FileNotFoundError
        if self.path.suffix == ".gz":
            with gzip.open(self.path, "rt") as file:
                self.data = msgspec.json.decode(file.read())
        else:
            with open(self.path, "r") as file:
                self.data = msgspec.json.decode(file.read())
        self.variant_dict = self._get_variant_dict()

    def _get_variant_dict(self) -> dict[str, tuple[str | None, list[str]]]:
        """Create a dictionary mapping variant IDs to their type and overlapping genes from the annotated JSON data."""
        json_by_variant = {}
        for position in self.data.get("positions", []):
            # Get variant type
            variants = position.get("variants", [{}])
            variant_type = variants[0].get("variantType", None)  # if variants else None

            # Get overlapping genes
            genes = (
                sorted(
                    {
                        transcript["hgnc"]
                        for transcript in variants[0].get("transcripts", [])
                        if transcript.get("hgnc")
                    }
                )
                if variants
                else []
            )

            # Generate variant IDs for each alternate allele
            for alternate in position.get("altAlleles", []):
                variant_id = get_variant_id(
                    position["chromosome"],
                    position["position"],
                    position["refAllele"],
                    alternate,
                )
                json_by_variant[variant_id] = (variant_type, genes)
        return json_by_variant


def get_variant_id(
    chromosome: str, position: int, reference: str, alternate: str
) -> str:
    """Create the shared variant identifier used by the key variant sources."""
    return f"{chromosome}:{position}:{reference}>{alternate}"


class MetricsOutputTsv(WorkflowOutput):
    """Input class for MetricsOutput TSV files produced by different workflows.

    Attributes:
        path: Path to MetricsOutput.tsv (Path)
        headers: Parsed header values (list[str])
        sections: Parsed MetricsOutput sections (dict[str, polars.DataFrame])
    """

    def __init__(
        self,
        config_yaml: str | Path,
        inpred_nomenclature: str | Path,
        root_path: str | Path,
    ):
        """Initialize MetricsOutputTsv."""
        super().__init__(
            config_yaml,
            inpred_nomenclature,
            root_path,
        )
        self._parse()

    @classmethod
    def create(cls, workflow_output: WorkflowOutput):
        """Create MetricsOutputTsv from an existing WorkflowOutput."""
        obj = cls.__new__(cls)
        obj.__dict__.update(workflow_output.__dict__)
        obj._parse()
        return obj

    def _parse(self):
        """Parse MetricsOutput.tsv."""
        self.path = Path(
            os.path.join(
                self.root,
                self.config.metrics_output_tsv[self.workflow_id],
            )
        )

        if not self.path.is_file():
            logger.error(f"MetricsOutput TSV missing: File {self.path} does not exist.")
            raise FileNotFoundError

        self.headers, self.sections = Parse_section_tsv(
            str(self.path),
            ["Header"],
        )

    def __eq__(self, other):
        """Assess if two instances of this class are equal."""
        if not isinstance(other, MetricsOutputTsv):
            return False
        if not super().__eq__(other):
            return False
        if self.path != other.path:
            return False
        if self.headers != other.headers:
            return False
        if self.sections.keys() != other.sections.keys():
            return False
        return all(
            self.sections[name].equals(other.sections[name]) for name in self.sections
        )
