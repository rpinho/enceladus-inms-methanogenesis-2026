"""Index CDA MP (multiplier = TOF mass spectrum) signal files by START_TIME.
Reads PDS3 .LBL text only; never executes anything from the archive.
Usage: python3 -I src/cda_mp_index.py <vol_root_dir> <out_csv>
Writes volume,mp_file,start_time,rows for every MP_*.LBL under <vol_root_dir>/COCDA_*/DATA/MPSIGNALS_*/"""
import csv, pathlib, re, sys

def main(root, out):
    rows = []
    for lbl in sorted(pathlib.Path(root).glob("COCDA_*/DATA/MPSIGNALS_*/MP_*.LBL")):
        t = lbl.read_text(errors="replace")
        st = re.search(r'START_TIME\s*=\s*"([^"]+)"', t)
        nr = re.search(r'^\s*ROWS\s*=\s*(\d+)', t, re.M)
        rows.append([lbl.parts[-4], str(lbl.relative_to(root)).replace(".LBL", ".TAB"),
                     st.group(1) if st else "", nr.group(1) if nr else ""])
    rows.sort(key=lambda r: (r[2], r[1]))
    with open(out, "w", newline="") as f:
        w = csv.writer(f); w.writerow(["volume", "mp_file", "start_time", "rows"]); w.writerows(rows)
    print(len(rows), "MP spectra indexed")

if __name__ == "__main__":
    main(*sys.argv[1:3])
