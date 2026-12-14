"""Extract INMS L1A rows within +/-20 min of closest approach for each flyby into work/l1a_<flyby>.npz.
Streams hourly CSVs with usecols + chunks (memory < 0.5 GB)."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
FLY = {"E14": "2011274", "E17": "2012087", "E18": "2012105", "E21": "2015301"}
CA_HOUR = {"E14": 13, "E17": 18, "E18": 14, "E21": 15}
COLS = ["time_ca", "source", "mass_per_charge", "c1counts", "c2counts", "coadd_cnt", "alt_t",
        "sc_vel_t_x", "sc_vel_t_y", "sc_vel_t_z", "ram_angle_t", "mass_table", "velocity_comp",
        "data_reliability", "csp_fil_3_status", "osp_fil_1_status", "ipnum", "scan_num"]
WIN_MS = 20 * 60 * 1000


def read(path):
    names = pd.read_csv(path, nrows=0).columns.str.strip().str.lower().tolist()
    use = [c for c in COLS if c in names]
    parts = []
    for ch in pd.read_csv(path, skiprows=3, header=None, names=names, usecols=use, chunksize=20000,
                          skipinitialspace=True, low_memory=False):
        ch["time_ca"] = pd.to_numeric(ch["time_ca"], errors="coerce")
        parts.append(ch[ch["time_ca"].abs() <= WIN_MS])
    return pd.concat(parts)


def main(fly):
    h = CA_HOUR[fly]
    d = ROOT / "data/raw/inms" / fly / "V2.0"
    dfs = []
    for hh in (h - 1, h, h + 1):
        f = d / f"{FLY[fly]}{hh:02d}_L1A_06.CSV"
        if f.exists():
            dfs.append(read(f))
    df = pd.concat(dfs).sort_values("time_ca")
    out = {}
    for c in df.columns:
        v = df[c]
        if c in ("source", "csp_fil_3_status", "osp_fil_1_status", "data_reliability"):
            out[c] = np.asarray(v.astype(str).str.strip().str.strip('"').tolist(), dtype="U16")
        else:
            out[c] = pd.to_numeric(v, errors="coerce").to_numpy(dtype=float)
    np.savez_compressed(ROOT / f"work/l1a_{fly}.npz", **out)
    print(fly, len(df), dict(pd.Series(out["source"]).value_counts()))


if __name__ == "__main__":
    for f in (sys.argv[1:] or FLY):
        main(f)
