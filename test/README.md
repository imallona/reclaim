# Tests

This directory contains the test suite for REclaim. Tests are run with pytest and cover the Python scripts in workflow/scripts/ and the evaluation logic.

See also: the main [README.md](../README.md) for pipeline usage.

## Running the tests

All commands below assume the repository root as the working directory unless stated otherwise.

### Unit and integration tests

Install dependencies:

```
pip install pytest pytest-cov scipy
```

Run unit and integration tests:

```
pytest test/unit/ test/integration/ -v
```

Run with coverage:

```
pytest test/unit/ test/integration/ --cov=workflow/scripts --cov-report=term-missing
```

### Snakemake dry-run tests

These require snakemake in PATH and are tagged with the `workflow` marker. Run via pytest (from the repo root):

```
pytest test/workflow/test_snakemake_dryrun.py -v -m workflow
```

Or run the dry-runs directly with snakemake from the `workflow/` directory:

```
cd workflow

snakemake --configfile configs/simulation_smartseq2.yaml --dry-run --quiet
snakemake --configfile configs/simulation_chromium.yaml  --dry-run --quiet
snakemake --configfile ../test/workflow/configs/test_sc.yaml --dry-run --quiet

snakemake --configfile ../test/workflow/configs/test_bulk_single_end.yaml --dry-run --quiet
snakemake --configfile ../test/workflow/configs/test_bulk_paired_end.yaml --dry-run --quiet

snakemake -s ../test/workflow/Snakefile_test \
  --configfile ../test/workflow/configs/test_negative_control.yaml \
  --dry-run --quiet
```

### Negative control workflow (full run)

Requires reference data accessible from the runner and snakemake with conda support. Run from the `workflow/` directory:

```
cd workflow

snakemake -s ../test/workflow/Snakefile_test \
  --configfile ../test/workflow/configs/test_negative_control.yaml \
  --use-conda \
  --cores 4 \
  --conda-frontend mamba
```


## Directory layout

```
test/
  unit/                    unit tests for individual script functions
  integration/             end-to-end tests using synthetic input files
  workflow/                snakemake dry-run tests and the negative control workflow
    Snakefile_test         test workflow that reuses the production snmk modules
    configs/               config for the negative control run
    envs/                  conda environment for test workflow rules
```


## Unit tests (test/unit/)

Each file targets one script in workflow/scripts/.


## Integration tests (test/integration/)

test_feature_set_consistency.py checks that a perfect observer gets metrics of 1.0 for genic_repeats and intergenic_repeats at every granularity. Ground truth is filtered at the locus level before aggregation (valid_locus_ids in load_ground_truth).

test_metamorphic.py tests properties that must hold across input transformations without needing exact expected values:

- scale invariance: multiplying observed counts by a constant does not change Pearson or Spearman
- scaling does change log1p_rmse
- monotone recall: adding true positives never decreases recall
- noise degrades metrics: progressively noisier observers give lower Pearson
- perfect beats null: a perfect observer strictly outperforms a zero observer on all metrics
- granularity aggregation consistency: a perfect locus-level count matrix summed to family_id also gives metrics of 1.0
- random counts give low correlation (below 0.7 for 50-feature random data)


## Workflow tests (test/workflow/)

test_snakemake_dryrun.py verifies that snakemake --dry-run succeeds for both simulation configs (smartseq2 and chromium), the bulk test configs (test_bulk_single_end and test_bulk_paired_end), the single-cell test config (test_sc), and the test negative control config. Tests are skipped if snakemake is not in the PATH and are marked with the workflow marker.

Snakefile_test is a separate Snakemake workflow that includes all production snmk modules and adds the negative control rules:

simulate_from_genes runs simulate_reads.py with the Ensembl gene GTF instead of the repeat GTF. Reads come from gene body regions rather than repeat elements. This gives a ground truth over gene features.

check_negative_control_recall runs evaluate.py comparing that gene-body ground truth against the repeat quantification output and asserts that recall is below the threshold in testing.negative_control_max_recall (default 0.10). A low recall means the pipeline correctly does not attribute gene-body reads to repeat elements.

The conda environment for these rules is defined in test/workflow/envs/test_evaluation.yaml (python, scipy, pandas, numpy).


## GitHub Actions

.github/workflows/tests.yml defines three jobs:

unit-and-integration runs on every push and pull request. It uses plain Python and does not need any bioinformatics tools installed.

snakemake-dryrun runs on every push and pull request. It installs snakemake via micromamba and runs dry-run checks on all production configs (simulation, bulk, sc) and the test Snakefile. Dry-runs do not trigger conda installs.

negative-control-run is only triggered manually (workflow_dispatch) or when the repository variable ENABLE_FULL_INTEGRATION is set to true. It runs the full negative control workflow with --use-conda and requires reference data to be accessible from the runner.
