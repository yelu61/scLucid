# Testing Guide

## What each test layer establishes

- **Components:** inputs, patient/specimen identity, calculations, failure paths
  and reproducibility. One Q may use several components; it need not be one function.
- **Q tasks:** test an explicit version, design branch and intended use, including
  sample-level effects, uncertainty, coverage and non-estimable results. A passing
  script is not independent scientific validation.
- **Research scenarios:** assess task selection, cross-Q feature/unit/denominator
  handoffs, data reuse, interpretation and user effort. Outcome-informed discovery
  must not be relabeled independent validation. This evaluation is planned in
  the [roadmap](../docs/roadmap/index.md#research-entry-plan); component tests do
  not establish that the original clinical question has been answered.

Formal program pilot runners live in `validation/tumor/`; their lightweight
behavior checks live in `tests/tumor/`. Do not run full biological benchmarks
merely to check a file move or a documentation edit.

## Baseline test gates

Run the standard pre-merge checks:

```bash
scripts/run_test_gates.sh
```

To run the gates in the local single-cell environment without manually
activating it:

```bash
MAMBA_EXE=/opt/homebrew/bin/mamba \
SCLUCID_TEST_ENV_PATH=/Users/luye/micromamba/envs/scrna-env \
scripts/run_test_gates.sh
```

This runs:
- `compileall` syntax checks on package and test files
- Import/public-surface smoke tests
- Core config/public API tests
- Lightweight integration coverage for QC metrics, preprocessing normalization, and clustering entry points

If the script reports that `pytest` is missing, install the development extras:

```bash
python -m pip install -e ".[dev]"
```

## Useful direct commands

```bash
# Full test collection sanity
PYTHONPATH=src MPLCONFIGDIR=/tmp/mplcfg NUMBA_CACHE_DIR=/tmp/numba-cache pytest --collect-only -q

# Smoke-only
PYTHONPATH=src MPLCONFIGDIR=/tmp/mplcfg NUMBA_CACHE_DIR=/tmp/numba-cache pytest -m smoke -q

# Integration-only
PYTHONPATH=src MPLCONFIGDIR=/tmp/mplcfg NUMBA_CACHE_DIR=/tmp/numba-cache pytest -m integration -q

# PBMC golden-path acceptance test
/Users/luye/micromamba/envs/scrna-env/bin/python -m pytest -q tests/integration/test_pbmc_golden_path.py -m "slow and integration"
```

The PBMC golden-path test runs a 300-cell subset of `data/pbmc3k.h5ad` through
QC, preprocessing, analysis, annotation, figure export, manifest writing, and
final `.h5ad` serialization. It is marked `slow` and `integration`, so keep it
outside the fastest edit-test loop unless the workflow boundary changed.
