"""Parse PDS INMS calibration table 2004001_CAL_05.CSV (V2.0 EXTRAS/SOFTWARE) into a long CSV:
species,mz,rel_intensity (base=1),sens,sigma_sens,source,gas,file_flag. Closed source (CS) only."""
import csv, sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "data/raw/inms/docs/CO-S-INMS-3-L1A-U-V2.0/EXTRAS/SOFTWARE/2004001_CAL_05.CSV"
MAP = {"H2O": "H2O", "H2": "H2", "CH4": "CH4", "CO2": "CO2", "NH3": "NH3", "CO": "CO", "N2": "N2",
       "HCN": "HCN", "C2H2": "C2H2", "C2H4": "C2H4", "C2H6": "C2H6", "C3H6": "C3H6", "C3H8": "C3H8",
       "O2": "O2", "AR": "Ar", "H2S": "H2S", "CH3OH": "CH3OH", "H2CO": "H2CO",
       # out-of-library contaminants for control C2b
       "C2H3CN": "C2H3CN", "C2H5CN": "C2H5CN", "C2HCN": "C2HCN", "C2N2": "C2N2", "C4H2": "C4H2",
       "C4H6": "C4H6", "C6H6": "C6H6", "CH2CCH2": "CH2CCH2", "CH3CCH": "CH3CCH", "CH3CN": "CH3CN"}
rows = []
with open(SRC, newline="") as fh:
    for r in csv.DictReader(fh):
        f = r["Formula"].strip().upper()
        print(r["Source"], r["Gas"], f, r["File"], r["Filament"], r["El_En"], r["MajPk"], r["Sens"], r["Sigma_Sens"], r["NumPks"], file=sys.stderr)
        if r["Source"].strip() != "CS" or f not in MAP:
            continue
        sp = MAP[f]
        for k in range(1, 41):
            m, v = r.get(f"Mass_{k:02d}") or "", r.get(f"Frac_{k:02d}") or ""
            if m.strip() and v.strip():
                rows.append([sp, round(float(m)), float(v), float(r["Sens"]), float(r["Sigma_Sens"]),
                             "PDS INMS 2004001_CAL_05 (CS)", r["Gas"].strip(), r["File"].strip()])
out = ROOT / "data/fragpatterns_inms_pds.csv"
with open(out, "w", newline="") as fh:
    w = csv.writer(fh); w.writerow(["species", "mz", "rel_intensity", "sens", "sigma_sens", "source", "gas", "file_flag"]); w.writerows(rows)
print(out, len(rows), file=sys.stderr)
