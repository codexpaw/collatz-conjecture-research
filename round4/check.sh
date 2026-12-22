#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
export PATH="$HOME/.elan/bin:$PATH"
python3 --version
python3 -B certificates.py
python3 -B entropy.py
python3 -B verify.py
python3 -B controls.py
lean --version
lean Digits.lean
echo 'Round 4 finite checks passed.'
