#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
python3 --version
for name in gates denominators contrasts tensor_test pairs; do
    printf '\n== %s ==\n' "$name"
    python3 -B "$name.py"
done
export PATH="$HOME/.elan/bin:$PATH"
lean --version
lean Companion.lean
echo 'All checks passed.'
