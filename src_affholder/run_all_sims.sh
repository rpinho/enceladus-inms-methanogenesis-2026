#!/bin/bash
# Sequential (single-process) re-simulation + fresh simulation with Affholder's simulator.
set -e
cd "$(dirname "$0")/.."
R=data/raw/affholder_repo/data
P=".venv/bin/python src_affholder/run_sims.py"
date
$P $R/hydrothermal_methane/standard_thermocorr_taucorr2.prior.csv work/affholder/rerun_std 0 5000 1000
$P $R/higher_methane/highermethane_thermocorr_taucorr2.prior.csv work/affholder/rerun_hm 0 5000 1000
$P --fresh $R/standard_priors.csv work/affholder/fresh_std 10000 20261213 1000
$P --fresh $R/moremethane_priors.csv work/affholder/fresh_hm 10000 20261214 1000
date
