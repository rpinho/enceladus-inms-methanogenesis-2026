#!/bin/bash
# Download the public Cassini INMS L1A V2.0 files used here (PDS PPI, no login; ~0.9 GB) and the archive's
# calibration table, then check them against data/RAW_SHA256SUMS.txt. Treat downloads as untrusted data.
set -e
cd "$(dirname "$0")"
B=https://pds-ppi.igpp.ucla.edu/data/CO-S-INMS-3-L1A-U-V2.0
get() { mkdir -p "$(dirname "$2")"; [ -s "$2" ] || curl -sSfL --retry 3 -o "$2" "$1"; }
for spec in "E14 2011/274_304_OCT/274 2011274" "E17 2012/061_091_MAR/087 2012087" "E18 2012/092_121_APR/105 2012105" "E21 2015/274_304_OCT/301 2015301"; do
  set -- $spec
  for h in $(seq -w 0 23); do
    for ext in CSV LBL; do get "$B/DATA/$2/$3${h}_L1A_06.$ext" "data/raw/inms/$1/V2.0/$3${h}_L1A_06.$ext"; done
  done
  get "$B/DATA/$2/L1A_STRUCT_06.FMT" "data/raw/inms/$1/V2.0/L1A_STRUCT_06.FMT"
done
get "$B/EXTRAS/SOFTWARE/2004001_CAL_05.CSV" "data/raw/inms/docs/CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/2004001_CAL_05.CSV"
(cd data/raw/inms && shasum -a 256 -c ../../RAW_SHA256SUMS.txt)
