"""Print a markdown table (path | bytes | sha256) for files given on stdin (one path per line).
Usage: find ... | python3 -I src/file_manifest.py <root_to_strip>"""
import hashlib, os, sys
root = sys.argv[1].rstrip("/") + "/"
print("| file | bytes | sha256 |\n|---|---|---|")
for line in sys.stdin:
    p = line.rstrip("\n")
    if not p or not os.path.isfile(p):
        continue
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    print(f"| {p.replace(root, '')} | {os.path.getsize(p)} | {h.hexdigest()} |")
