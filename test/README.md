# Tests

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
