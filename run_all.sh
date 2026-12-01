#!/usr/bin/env bash
set -e
cd "$(dirname "$0")"
python -m pytest -q tests
python figures/run_designs.py
python figures/run_sensitivity.py
cd figures
for f in fig*_*.py figS*_*.py; do
  [ "$f" = "run_designs.py" ] || python "$f"
done
