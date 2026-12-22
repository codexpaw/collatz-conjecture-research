#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
export PATH="$HOME/.elan/bin:$PATH"
python3 --version
for task in audit meetings transport completion clocks relative; do
    printf '\n== %s ==\n' "$task"
    python3 -B "$task.py"
done
lean --version
lean Spacing.lean
lean ../directions/Companion.lean
lean ../lean/Excursion.lean
echo "All round 3 checks passed."
