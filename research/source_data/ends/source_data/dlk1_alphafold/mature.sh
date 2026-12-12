#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
envdir="${DLK1_FOLD_ENV:-$HOME/.local/share/dlk1-fold/env}"
export XLA_PYTHON_CLIENT_MEM_FRACTION=0.55
export TF_FORCE_UNIFIED_MEMORY=0
export XLA_PYTHON_CLIENT_PREALLOCATE=false
mkdir -p mature_msa
for form in del219 del303; do
    awk '/^>/{print;next}{print substr($0,24)}' "msa/$form.a3m" > "mature_msa/$form.a3m"
done
"$envdir/bin/colabfold_batch" --model-type alphafold2_ptm --num-models 3 --num-recycle 3 --num-seeds 1 --random-seed 0 --recompile-padding 40 mature_msa mature_predictions
