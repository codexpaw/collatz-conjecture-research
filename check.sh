#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
export PATH="$HOME/.elan/bin:$PATH"
python3 --version
for target in trace slices peak bounds independent controls visibility; do
    printf '\n== %s ==\n' "$target"
    python3 -B "src/$target.py"
done
printf '\n== Lean ==\n'
lean --version
lean lean/Slice.lean
lean lean/Excursion.lean
echo 'All checks passed.'
