#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
export PATH="$HOME/.elan/bin:$PATH"
python3 --version
for f in cost separation verify extremes; do
  python3 -B "$f.py"
done
lean --version
lean Cuts.lean
lean Extremes.lean
echo 'All Round 5 finite tests and Lean checks passed.'
