# Installation Guide

## Requirements

**Python Version**: 3.9 or higher

Dependency declarations live in `pyproject.toml`: Scanpy >= 1.9 and Pydantic >= 2,
plus AnnData, NumPy, pandas, SciPy and the listed plotting/IO dependencies.
The current preview acceptance environment uses Python 3.11; package metadata
alone is not evidence of testing on every declared Python version.

## Quick Install

Install from PyPI (recommended for most users):

    pip install sclucid

Install with all optional dependencies:

    pip install "sclucid[all]"

Install with specific extras:

    # Analysis tools (Leiden, Scrublet, CellTypist, etc.)
    pip install "sclucid[analysis]"

    # External tools (scVelo, CellPhoneDB, etc.)
    pip install "sclucid[tools]"

    # Developer test/tool dependencies, not a separate development version
    pip install "sclucid[dev]"

## Install from Source

For the latest development version:

    git clone https://github.com/yelu61/scLucid.git
    cd scLucid
    pip install -e .

Install with extras:

    pip install -e ".[all]"

For the canonical Step1–Step4 notebooks, use the narrower installation:

    pip install -e ".[analysis,de]"

`analysis` supplies the Scrublet and Leiden defaults; `de` supplies PyDESeq2
and optional enrichment. Integration, CNV, velocity and spatial backends need
their own extras only when those branches are selected. Uncommitted preview
changes require this local editable checkout; they are not included in an
existing PyPI release or a different GitHub revision.

## Verify Installation

After installation, verify that scLucid is working:

    python -c "import scLucid; print(scLucid.__version__)"

Run the test suite (optional):

    pytest tests/

## Optional Dependencies

### Analysis Extras

- **scrublet**: Doublet detection
- **celltypist**: Automated cell type annotation
- **igraph**, **leidenalg**: Graph clustering used by Step2
- **cosg**: Fast marker gene detection
- **hdbscan**: Density-based clustering

### Other Extras

- `de`: **pydeseq2** and **gseapy** for pseudobulk DE and enrichment
- `velocity`: **scvelo** for RNA velocity
- `integration`: **harmonypy**, **scanorama**, **scvi-tools** and other integration backends
- `tools`: advanced adapters, including **triku** for alternative HVG selection
- `spatial`: **squidpy** and spatial utilities

R bridges such as **rpy2** are not part of the maintained default
QC/preprocess path. Prefer Python-native defaults and use Scanpy's
optional `scanpy.external` integrations only when the environment is
already prepared.

## Development Setup

For contributors:

    # Clone repository
    git clone https://github.com/yelu61/scLucid.git
    cd scLucid

    # Create virtual environment
    python -m venv venv
    source venv/bin/activate  # On Windows: venv\Scripts\activate

    # Install development dependencies
    pip install -e ".[dev]"

    # Run lightweight project gates
    scripts/run_test_gates.sh

    # Or run them in the maintained local single-cell environment
    MAMBA_EXE=/opt/homebrew/bin/mamba \
    SCLUCID_TEST_ENV_PATH=/Users/luye/micromamba/envs/scrna-env \
    scripts/run_test_gates.sh

    # Install pre-commit hooks (optional)
    pre-commit install

## Troubleshooting

### Pydantic Import Error

If you see `ModuleNotFoundError: No module named 'pydantic'`:

    pip install pydantic>=2.0

### Scanpy Import Error

If scanpy fails to import with library loading errors (macOS):

    # Reinstall scipy with conda
    conda install -c conda-forge scipy

    # Or use micromamba
    micromamba install -c conda-forge scipy

### Memory Issues

For large datasets, enable low-memory mode:

    from scLucid.config import set_config
    set_config(low_memory_mode=True, chunk_size=1000)

## Next Steps

- `quickstart` - Get started with a basic workflow
- `examples/02_key_api/qc_preprocess_review.py` - stage-level QC +
  preprocessing with review-summary inspection
- `examples/03_notebooks/Step1-Data_preprosessing.ipynb` - cell-by-cell
  QC and preprocessing; writes `Step1-sce_cleaned.h5ad` and
  `Step1-sce_preprocessed.h5ad`
- `examples/03_notebooks/Step2-Celltype_annotation.ipynb` - clustering,
  annotation review and optional malignancy evidence; writes
  `Step2-sce_annotated.h5ad`
- `examples/03_notebooks/Step3-Composition_Pseudobulk_DE.ipynb` -
  sample-level composition and pseudobulk comparisons
- `examples/03_notebooks/Step4-Optional_Advanced_Analyses.ipynb` -
  selected program, target and supporting analyses
- `best_practices` - Recommended practices for scLucid usage
