#!/usr/bin/env bash
# Snakemake activates the newly created environment before running this hook.
#
# The conda-explicit-spec pin file (integration.linux-64.pin.txt) only
# captures conda packages. When Snakemake uses it to build this env, it runs
# a plain `conda create --file`, which has no mechanism to also install the
# pip-only packages from integration.yaml's `pip:` section. This hook makes
# sure those get installed regardless of whether the pin file or the yaml
# fallback was used to build the environment.
set -euo pipefail
: "${CONDA_PREFIX:?Run this hook inside the new Snakemake Conda environment}"
"$CONDA_PREFIX/bin/pip" install \
    harmonypy==0.0.10 \
    rapids-singlecell-cu12==0.16.1
