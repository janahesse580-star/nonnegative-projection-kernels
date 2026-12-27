"""Validate the archived thread experiment using decimal arithmetic on printed data."""
from pathlib import Path
from decimal import Decimal as D
from hashlib import sha256
from itertools import product
import sys
ROOT = Path(__file__).resolve().parents[1]
def need(flag, text):
    if not flag:
        raise ValueError(text)
def parse(path):
    s = path.read_text(encoding="ascii")
    rows = s.splitlines()
    need(len(rows) == 62, "incomplete output")
    need(rows[0] == "path n k/n x W predicted_log measured_log error grid", "columns")
    need(rows[-1] == "PASS 60 fixed-mass finite-section tests with two grids", "status")
    data = [row.split() for row in rows[1:-1]]
    expected = product(["bulk", "tilt"], [2**17, 2**24],
                       [D("0.25"), D("1"), D("4")], [D(s) for s in ("-1.25","-0.5","0","0.5","1.25")])
    for row, key in zip(data, expected, strict=True):
        need(len(row) == 9, "row width")
        need((row[0],int(row[1]),D(row[2]),D(row[3])) == key, "sample order")
        need(all(D(x).is_finite() for x in row[1:]), "nonfinite")
        need(0 <= D(row[8]) < D("0.0002"), "grid")
        if key[1] == 2**24:
            need(abs(D(row[7])) < D(".055"), "profile")
            if abs(key[3]) > 1:
                eta = D(row[5])
                v = D(row[6])
                need(min(abs(v), abs(2*eta-v), abs(-eta-v)) > D(".35"), "negative control")
    print(path.name, "LF SHA256", sha256(s.encode("ascii")).hexdigest())
    return data
def compare(a,b, verbose=False):
    counts = [0]*9
    peaks = [D(0)]*9
    rows = 0
    for n,(u,v) in enumerate(zip(a,b,strict=True),1):
        if u == v:
            continue
        rows += 1
        for j,(x,y) in enumerate(zip(u,v,strict=True)):
            if x == y:
                continue
            need(j >= 4,"input mismatch")
            d = abs(D(x)-D(y))
            counts[j] += 1
            peaks[j] = max(peaks[j],d)
            if verbose:
                print("row",n,"key"," ".join(u[:4]),"column",j+1,x,y,"abs",d)
    print("rows",len(a),"changed rows",rows,"changed cells",sum(counts),"out of",9*len(a))
    print("changed by column",*counts)
    print("largest absolute printed difference by column",*peaks)
    for x in [a,b]:
        print("max grid",max(D(r[8]) for r in x),"max large-n profile error",
              max(abs(D(r[7])) for r in x if int(r[1]) == 2**24))
    return rows,counts,peaks
def main():
    a = parse(ROOT/"results"/"mass_sections.txt")
    b = parse(ROOT/"results"/"mass_sections.blas1.txt")
    rows,counts,peaks = compare(a,b,"--show" in sys.argv)
    need(rows==10 and counts==[0,0,0,0,0,0,3,0,8],"change counts")
    need(peaks==[D(0)]*6+[D("1e-12"),D(0),D("1e-11")],"change peaks")
    print("PASS archived decimal comparison, no change of a stored reference")
if __name__ == "__main__":
    main()
