#!/usr/bin/env bash
# ==============================================================================
# Script      : conda_environment_setup.sh
# Purpose     : Install Miniconda and set up isolated Conda/Bioconda
#               environments used throughout this internship.
# Module      : Module 1 - Foundations of Bioinformatics & Linux Environment
#               (Class 03: Environment Setup / Class 04: Linux Command Line)
# Usage       : Run section by section in a Linux / WSL / Ubuntu terminal.
# ==============================================================================

# ------------------------------------------------------------------------------
# 1. Install Miniconda
# ------------------------------------------------------------------------------
wget https://repo.anaconda.com/miniconda/Miniconda3-latest-Linux-x86_64.sh
bash Miniconda3-latest-Linux-x86_64.sh
# Follow the interactive prompts (accept the license, confirm the install
# location, and allow the installer to initialize conda). Then close and
# reopen your terminal so the (base) environment is picked up.

# If the install ever needs to be redone from scratch:
# rm -rf ~/miniconda3

# ------------------------------------------------------------------------------
# 2. Add the standard bioinformatics channels (recommended order matters)
# ------------------------------------------------------------------------------
conda config --add channels defaults
conda config --add channels bioconda
conda config --add channels conda-forge

# ------------------------------------------------------------------------------
# 3. Everyday Conda environment management commands
# ------------------------------------------------------------------------------
conda create -n environment_name            # create a new environment
conda activate environment_name             # activate an environment
conda deactivate                            # deactivate the current environment
conda env list                              # list all environments
conda remove --name environment_name --all  # permanently delete an environment

# ------------------------------------------------------------------------------
# Notes
# ------------------------------------------------------------------------------
# * Every tool used in this repository (Trimmomatic, FastQC, BWA, SPAdes,
#   Prokka, Panaroo, IQ-TREE, etc.) is installed into its OWN dedicated Conda
#   environment (see the individual scripts in each module folder). This
#   avoids dependency conflicts between tools that require different
#   versions of shared libraries such as Python or BLAST.
# * If /tmp runs out of space during a large install or analysis run, either
#   clear it (sudo rm -rf /tmp/*) or point TMPDIR at a larger disk:
#     mkdir -p ~/tmp_large && export TMPDIR=~/tmp_large
