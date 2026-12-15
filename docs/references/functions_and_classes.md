# Functions and classes

## Functions

### `tsoppy.general.file_parser.Parse_section_tsv`

The function parses a sectioned tsv file and returns potential headers and a dictionary containing the tables within the sections.

#### Input

1. `path: str`: Path to sectioned tsv file. The file may contain headers on top of the first section and the sections need to be separated by at least one empty line.

    ```tsv
    some header information
    more header information

    [section1]
    column1 column2
    1   one
    2   two
    3   three

    [section2]
    key1 value1
    key2 value2
    ```

1. `key_value_sections: list[str]`: List of strings representing sections that are known to be key value pairs. Pass an empty list if no sections contain key-value pairs.

    ```python
    ['section2']
    ```

#### Output

1. `list[str]`: Each field on top of the first section is parsed if it is not an empty string, added to the list and returned. These fields usually contain header information.

    ```python
    ['some header information', 'more header information']
    ```
1. `dict[str, polars.DataFrame]`: A dictionary where the keys are the section names and the values are the tables (or any defined key value pairs) inside those sections represented as [data frames](https://docs.pola.rs/api/python/stable/reference/dataframe/index.html). The first row of each table is treated as column names unless the section is a list of key value pairs. Then the first column is converted to column names.

    ```python
    {
        'section1': polars.DataFrame({
            'column1': [1, 2, 3],
            'column2': ['one', 'two', 'three']
        }),
        'section2': polars.DataFrame({
            'key1': ['value1'],
            'key2': ['value2']
        })
    }
    ```

### `tsoppy.baf_plot.main.Generate_baf_plots`

Creates two variant allele fraction (BAF/VAF) plots per DNA sample of a TSO500 run, one by genomic position and one by variant order, and optionally one TSV of the plotted variants per plot. See [`baf_plot.md`](baf_plot.md) for the options.

#### Input

1. `config_yaml: Path`, `inpred_nomenclature: Path`: tsoppy config and InPreD nomenclature YAML.
1. `input_directory: Path`: TSO500 run root directory.
1. `output_prefix: Path`: output path without extension.
1. `sample_ids: list[str] | None`: samples to plot; `None` selects all DNA samples.
1. Plot options: `min_dp`, `genomic_position_classes`, `variant_order_classes`, `snv_only`, `chromosomes`, `image_format`, `write_table`.

#### Output

1. `list[Path]`: paths of the written `<output_prefix>_<sample_id>_baf_plot-<genomic|variant_order>.<format>` and `.tsv` files.

## Classes

### `tsoppy.general.classes.WorkflowOutput`

Represents a workflow output directory and provides the workflow-aware context needed to locate downstream files.

### `tsoppy.general.classes.MetricsOutputTsv`

Parses individual `MetricsOutput.tsv` files and exposes their metric sections together with workflow type and version.

### `tsoppy.metric_plots.main.MetricPlots`

Normalizes metrics from different TSO500 workflows into a common representation. Combines selected runs, assigns run metadata, creates the master metrics table and joint sequencing QC table, and selects data for plotting.
