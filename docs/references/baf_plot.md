# BAF plot

The `baf-plot` subcommand creates two variant allele fraction (BAF/VAF) plots for each DNA tumour sample of a TSO500 run (DRAGEN 2.6.2.4 or LocalApp ruo-2.2.0.12) where each point represents a small variant classified by the TMB trace as germline (`GL_DB`, `GL_P`) or somatic (`SOM`):

1. **genomic plot**: variants at their cumulative genomic position, so chromosomes are drawn to scale.
1. **variant-order plot**: variants evenly spaced in genomic order; each chromosome start and each variant gets its own x-coordinate, as in the TSOPPI [C3] plot.

## Usage

> [!IMPORTANT]
> `--config` and `--nomenclature` are common options and must be given before the subcommand.

```bash
tsoppy --config config.yaml --nomenclature nomenclature.yaml \
    baf-plot --input /data/tso500/RUN001 --output plots/RUN001 --write-table
```

| Flag | Default / required | Description |
|---|---|---|
| `--config` | Required (before subcommand) | tsoppy config YAML with path patterns per workflow version |
| `--nomenclature` | Required (before subcommand) | InPreD nomenclature YAML |
| `--input` | Required | TSO500 run root directory containing `Logs_Intermediates/` |
| `--output` | Required | Output path without extension; missing folders are created |
| `--sample-ids` | Optional | Comma-separated list of sample IDs; if not provided, all samples with `Sample_Type` `DNA` are considered |
| `--min-dp` | `50` | Exclude variants at sites with read depth below this value (≥ 0) |
| `--genomic-position-classes` | `Germline_DB,Germline_Proxi,Somatic` | Comma-separated list of Illumina variant classes to be included in the genomic plot |
| `--variant-order-classes` | `Germline_DB` | Comma-separated Illumina variant classes in the variant-order plot |
| `--snv-only` | `false` | Plot SNVs only |
| `--chromosomes` | `all` | Category of chromosomes to include (`all` (chr1–22, X, Y), `autosomes` or `autosomes+X`) |
| `--format` | `png` | File format (`png` or `svg`) |
| `--write-table` | `false` | Write the plotted variants of each plot to a TSV file |

## Flow

```mermaid
flowchart LR
    A[WorkflowOutput<br/>config, nomenclature, run root] --> B[Sample selection<br/>--sample-ids or DNA samples]
    B --> C[SmallVariantGenomeVcf.create<br/>contig lengths from VCF header]
    C --> D[SmallVariantGenomeVcf.merge<br/>VCF + TMB trace + Nirvana JSON]
    C --> E[Chromosome layout<br/>offset, midpoint]
    D --> F[Plot table per plot<br/>filter class, depth, SNV;<br/>genome_pos, variant_order]
    E --> F
    F --> G["genomic plot"]
    F --> H["variant-order plot"]
    G --> I["&lt;output&gt;_&lt;sample_id&gt;_baf_plot-genomic.&lt;format&gt; / .tsv"]
    H --> J["&lt;output&gt;_&lt;sample_id&gt;_baf_plot-variant_order.&lt;format&gt; / .tsv"]
```

Samples are processed independently. A sample with a missing input file is logged and skipped; the command fails if no sample could be plotted. A sample whose VCF has no variant records gets plots with the chromosome layout only.

## Output

- `<output>_<sample_id>_baf_plot-<genomic|variant_order>.<format>`: baf plots where the Y-axis is the variant allele fraction (0–1, reference lines at 0, 0.5 and 1), red lines and labels mark chromosomes and somatic points are drawn on top.
- `<output>_<sample_id>_baf_plot-<genomic|variant_order>.tsv` (with `--write-table`): the variants of each plot, one row per variant, with columns `variant_ID, chrom, pos, genome_pos, variant_order, variant_type, Illumina_variant_class, class_label, overlapping_genes, DP, AF`. `overlapping_genes` is a comma-separated list.
