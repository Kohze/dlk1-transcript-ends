#!/bin/bash
set -euo pipefail
export XLA_PYTHON_CLIENT_MEM_FRACTION=0.55
export TF_FORCE_UNIFIED_MEMORY=0
export XLA_PYTHON_CLIENT_PREALLOCATE=false
cd "$(dirname "$0")"
envdir="${DLK1_FOLD_ENV:-$HOME/.local/share/dlk1-fold/env}"
"$envdir/bin/python" prepare.py
"$envdir/bin/python" -c 'import jax; print(jax.devices()); assert jax.devices()[0].platform=="gpu"'
"$envdir/bin/pip" freeze > versions.txt
"$envdir/bin/colabfold_batch" --model-type alphafold2_ptm --num-models 3 --num-recycle 3 --num-seeds 1 --random-seed 0 msa predictions
