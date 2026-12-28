# Run with Python 3 and openpyxl in an empty working directory.
# Example: python restore.py Additional_file_3.xlsx
import csv, gzip, hashlib, io, sys
from pathlib import Path
from openpyxl import load_workbook
f = Path(sys.argv[1])
out = Path(f.stem + "_restored")
out.mkdir(exist_ok=False)
wb = load_workbook(f, read_only=True, data_only=False)
lines = [r[2] or "" for r in wb["Source text"].values]
for row in list(wb["Index"].values)[1:]:
    i, sheet, start, end, path, width, eol, bom, digest = row
    target = (out / path).resolve()
    if out.resolve() not in target.parents:
        raise ValueError(path)
    cr = "\r\n" if eol == "CRLF" else "\n"
    if sheet == "Source text":
        text = cr.join(lines[int(start)-1:int(end)])
    else:
        buf = io.StringIO(newline="")
        writer = csv.writer(buf, lineterminator=cr)
        for r in wb[sheet].iter_rows(max_row=int(end), max_col=int(width), values_only=True):
            writer.writerow(r)
        text = buf.getvalue()
    raw = text.encode("utf-8-sig" if int(bom) else "utf-8")
    if hashlib.sha256(raw).hexdigest() != digest:
        raise ValueError("Data verification failed for " + path)
    target.parent.mkdir(parents=True, exist_ok=True)
    with target.open("xb") as h:
        h.write(gzip.compress(raw, mtime=0) if path.endswith(".gz") else raw)
print("Verified and restored", f.name, "to", out)
