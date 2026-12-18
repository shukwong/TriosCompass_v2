#!/bin/bash
# properties = {properties}

# exit on first error
set -o errexit

# Snakemake does not forward the controller's --jobscript to the worker.
export TRIOSCOMPASS_SGE_WORKER=1

# Limit math libraries while Snakemake loads the workflow. Each rule's shell
# receives its own thread count from Snakemake.
export OPENBLAS_NUM_THREADS=1 GOTO_NUM_THREADS=1 OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1

{exec_job}
