# 01 - Environment Setup

**Syllabus reference:** Module 1, Class 03 (Environment Setup - Ubuntu/WSL)
and Class 04 (Linux Command Line Mastery).

Every tool in this repository runs inside its own isolated Conda/Bioconda
environment. This keeps dependencies (Python versions, shared C libraries,
etc.) from conflicting between tools such as SPAdes, Prokka, or IQ-TREE.

| File | Description |
|---|---|
| [`conda_environment_setup.sh`](conda_environment_setup.sh) | Install Miniconda, add the bioconda/conda-forge channels, and manage per-tool Conda environments. |

## Recommended base setup

```bash
# 1. Install Miniconda (see conda_environment_setup.sh)
# 2. Add the standard bioinformatics channels
conda config --add channels defaults
conda config --add channels bioconda
conda config --add channels conda-forge
```

From here, each subsequent module creates its own dedicated environment
(e.g. `fastqc_env`, `spades_env`, `prokka_env`) right before installing and
running that module's tool.
