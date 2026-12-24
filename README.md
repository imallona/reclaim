<img src="docs/reclaim-logo.svg" alt="REclaim" height="20"/>

REclaim is a Snakemake pipeline that quantifies repetitive element expression in bulk and single-cell RNA-seq.

## Overview

One `Snakefile` runs five modes, selected by `pipeline_type` in the config:

- `simulation`: simulate reads from repeat loci (SmartSeq2 or 10x Chromium), align, quantify, and evaluate against the ground truth
- `bulk`: download FASTQs from SRA (paired or single), align with STAR, kallisto and salmon, quantify repeats and genes
- `sc`: download 10x Chromium FASTQs from SRA, run STARsolo and kallisto|bustools, quantify repeats and genes
- `noise_report`: render a report across simulation runs with different mutation rates
- `de_simulation`: count-level power benchmark for repeat differential expression under varying gene and repeat library sizes

Methods are described in [docs/methods.md](docs/methods.md).

## Requirements

- Snakemake 8+
- conda or mamba

Each rule installs its dependencies from a conda environment in `workflow/envs/`. The `*.linux-64.pin.txt` files there are explicit exports of the solved environments.

## Running

```
conda activate snakemake
cd workflow

snakemake --configfile configs/simulation_smartseq2.yaml --use-conda --cores 10
snakemake --configfile configs/simulation_chromium.yaml --use-conda --cores 10

snakemake --configfile ../test/workflow/configs/test_bulk_paired_end.yaml --use-conda --cores 10
snakemake --configfile ../test/workflow/configs/test_sc.yaml --use-conda --cores 10
```

The `Makefile` runs the simulation configs and the noise reports; `make help` lists the targets and `make CORES=20` sets the cores.

Alignment rules and the report rule declare `mem_mb` from `resources.max_mem_mb` (`resources.report_mem_mb` for the report). `--resources mem_mb=N` caps the concurrent sum.

The simulation evaluation report is written to `{base}/evaluation/evaluation_report.html`. Bulk and single-cell reports are written to `{base}/{report.output}`.

## Configuration

`workflow/configs/` has the SmartSeq2 and 10x Chromium simulation configs, each with a noise series at mutation rates of 0, 1, 5 and 10%. `test/workflow/configs/` has one small config per mode. `workflow/schemas/config.schema.yaml` lists every key.

Shared keys:

- `pipeline_type`: `simulation`, `bulk`, `sc`, `noise_report`, or `de_simulation`.
- `base`: output directory of the run.
- `indices_base`: directory for aligner indices, which runs can share.
- `feature_sets`: repeat subsets to quantify (`repeats`, `genic_repeats`, `intergenic_repeats`).
- `granularities`: aggregation levels (`gene_id`, `family_id`, `class_id`).
- `aligner_params.{aligner}.multimapper_modes`: `unique` or `multi` for STAR, STARsolo and Bowtie 2, `unique` or `em` for kallisto, `unique` or `noem` for alevin.

Simulation:

- `simulation.mutation_rate`: per-base substitution rate of the simulated reads.
- `extra_modules`: Snakemake files included after the simulation modules. Each can use their outputs and appends a function returning its targets to `extra_module_outputs`.

Real data (`real_data`):

- `dataset.samples`: SRA runs to download.
- `max_spots`: keep the first spots of each run, for a quick check.
- `library_layout`: `paired` (default) or `single`, for `bulk`.
- `sc_cbumi_index`, `sc_cdna_index`: fasterq-dump file numbers holding CB+UMI (default `2`) and cDNA (default `3`).
- `cb_length`, `umi_length`: barcode and UMI lengths, used by both STARsolo and kallisto bus.
- `report`: optional block that renders a user-supplied R Markdown file on the count tables.

## Testing

Unit, integration and Snakemake dry-run tests are in `test/`; see [test/README.md](test/README.md).

## Contact

izaskun dot mallona dot work at gmail.com

## License

GNU General Public License (GPL)
