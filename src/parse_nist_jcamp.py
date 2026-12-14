"""Parse NIST WebBook JCAMP-DX mass spectra into data/fragpatterns_nist.csv.
Usage: python3 -I src/parse_nist_jcamp.py <jcamp_dir> <out_csv>
Files are named <species>_C<casdigits>.jdx. Text-only parsing; nothing executed."""
import csv, pathlib, re, sys

def parse(path):
    txt = path.read_text(errors="replace")
    hdr = dict(re.findall(r"^##([^=]+)=(.*)$", txt, re.M))
    m = re.search(r"##PEAK TABLE=\(XY\.\.XY\)\s*(.*?)##END", txt, re.S)
    if not m:
        return hdr, []
    pts = [(float(x), float(y)) for x, y in re.findall(r"([\d.]+),([\d.]+)", m.group(1))]
    return hdr, pts

def main(d, out):
    rows = []
    for p in sorted(pathlib.Path(d).glob("*.jdx")):
        sp, cas = p.stem.split("_C")
        hdr, pts = parse(p)
        if not pts:
            print("no peaks:", p.name); continue
        base = max(y for _, y in pts)
        cas_fmt = hdr.get("CAS REGISTRY NO", cas).strip()
        url = f"https://webbook.nist.gov/cgi/cbook.cgi?JCAMP=C{cas}&Index=0&Type=Mass"
        for x, y in pts:
            rows.append([sp, cas_fmt, int(round(x)), round(y / base, 5), url])
    with open(out, "w", newline="") as f:
        w = csv.writer(f); w.writerow(["species", "cas", "mz", "rel_intensity", "source_url"]); w.writerows(rows)
    print(len(rows), "rows")

if __name__ == "__main__":
    main(*sys.argv[1:3])
