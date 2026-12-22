#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
compiler="${TECTONIC:-tectonic}"
for source in paper-collatz-rigidity.tex paper-collatz-capped-inverse-trees.tex paper-collatz-power-depth.tex; do
  "$compiler" --untrusted "$source"
done
