#!/bin/bash
# Full reproduction on a laptop (~1-2 h for the real fit; controls take several hours more).
set -e
cd "$(dirname "$0")"
python3 -m venv .venv && .venv/bin/pip install -q -r requirements.txt
./fetch_data.sh
mkdir -p work && cp data/affholder_samples/*.npz work/     # our runs of Affholder et al.'s simulator (src_affholder/)
.venv/bin/python -I src/parse_cal05.py
.venv/bin/python -I src/extract.py
.venv/bin/python -m pytest -q tests
.venv/bin/python -I src/fit_real.py --draws 400 --tag _A9     # seed 20261213
.venv/bin/python -I src/derive.py _A9                          # -> results/derived_A9.json
# Controls (each writes results/<name>_*.json; then src/eval_controls.py -> results/controls_summary.json):
#   .venv/bin/python -I src/controls2.py C1splice --n 500 --draws 60 --procs 2 --seed0 40000
#   .venv/bin/python -I src/controls2.py C1 --struct E21-osnb --n 500 --draws 60 --procs 2 --seed0 0
#   .venv/bin/python -I src/controls2.py C1 --struct E21-csn --n 200 --draws 60 --procs 2 --seed0 5000
#   .venv/bin/python -I src/eval_controls.py
