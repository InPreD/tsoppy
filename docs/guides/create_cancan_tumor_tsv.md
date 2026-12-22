# Create cancan tumor tsv

The `create-cancan-tumor-tsv` command creates a CANCAN-formatted tumor TSV from TSO500 workflow output. It reads the TMB trace for a selected sample, keeps somatic and germline-proximal variants, and writes the variants with CANCAN-compatible column names.

The command supports DRAGEN and LocalApp TSO500 outputs.

## Quick start

Common configuration options must be placed before the subcommand:

```bash
tsoppy \
    --config /path/to/config.yaml \
    --nomenclature /path/to/nomenclature.yaml \
    create-cancan-tumor-tsv \
    --tso500-output /path/to/tso500-output \
    --sample-id sample1 \
    --output-file sample1.cancan.tsv
```

The workflow output path should point to the TSO500 workflow output directory for one run. The sample ID must correspond to a sample in that workflow output.

View all available options with:

```bash
tsoppy create-cancan-tumor-tsv --help
```

## Command flags

```text
--config PATH            Path to the workflow configuration YAML.
--nomenclature PATH      Path to the InPreD nomenclature YAML.

--tso500-output PATH     TSO500 workflow output directory (required).
--sample-id TEXT         Sample ID whose TMB trace variants should be exported (required).
--output-file PATH       Destination TSV file (required).
--help                   Show command help and exit.
```

The `--config` and `--nomenclature` flags are global options and must precede `create-cancan-tumor-tsv`. The subcommand flags follow the subcommand name.

## Output

The generated TSV contains variants with `Status` values of `Somatic` or `Germline_Proxi`. It includes these columns:

```tsv
tumor_id  gene  plot_id  chr  start  vaf  n-tot  germline
...
```

The output is tab-separated. `germline` is set to `FALSE` for every exported variant.
