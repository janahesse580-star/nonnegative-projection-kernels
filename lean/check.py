"""Check the public partition, run Lean, and check the declared axiom reports."""
import argparse
from fractions import Fraction as Q
from pathlib import Path
import re
import subprocess

ROOT = Path(__file__).resolve().parent
SCALE = 1638400


def require(ok, message):
    if not ok:
        raise RuntimeError(message)


def check_nodes():
    source = (ROOT / "IntegerChecks.lean").read_text(encoding="utf8")
    rows = (ROOT.parent / "results/curvature-cover.tsv").read_text(encoding="ascii").splitlines()
    target = [(Q(a), Q(b), test) for a, b, test, _ in (r.split() for r in rows[1:])]
    tags = {"neg": "F<0", "pos": "F>0", "rise": "dF>0"}
    blocks = re.findall(r"def (\w+) : Bool := walk \.(\w+) (\d+) (\d+)\s*\[([\d\s,]+)\]", source)
    observed = []
    cursor = 0
    for name, tag, end, start, right in blocks:
        require(cursor == int(start), "disconnected blocks")
        for y in map(int, right.split(",")):
            require(cursor < y, "invalid cell")
            observed.append((Q(cursor, SCALE), Q(y, SCALE), tags[tag]))
            cursor = y
        require(cursor == int(end), "wrong block end")
        require(name + "Verified" in source.split("theorem allBlocks :")[1],
                "missing member of the joint proof")
    require(cursor == 3*SCALE and len(blocks) == 18 and len(target) == 499, "coverage")
    require(target == observed, "intervals or tests differ from TSV")
    print("PASS 18 blocks, 499 ordered cells, test labels and rational endpoints agree.")


def verify(path, prefix, expected, allowed):
    source = (ROOT / path).read_text(encoding="utf8")
    require(re.search(r"\b(sorry|admit|axiom|native_decide|unsafe|implemented_by|run_tac)\b",
                      source) is None, "unexpected declaration or tactic")
    reports = re.findall(r"^#print axioms (\w+)$", source, re.M)
    require(len(set(reports)) == len(reports) == expected, "missing axiom requests")
    cmd = prefix + ["lean", "-j", "2", "-T", "9000000", "-M", "3200", path]
    proc = subprocess.run(cmd, cwd=ROOT, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          encoding="utf8", errors="replace")
    print(proc.stdout, end="")
    require(proc.returncode == 0 and "warning:" not in proc.stdout, "Lean did not pass cleanly")
    for name in reports:
        st = re.findall(r"^'[^']*\." + re.escape(name) + r"' (.*)$", proc.stdout, re.M)
        require(len(st) == 1, "missing or duplicate report for " + name)
        if st[0] == "does not depend on any axioms":
            continue
        m = re.fullmatch(r"depends on axioms: \[(.*)\]", st[0])
        require(m and set(m[1].split(", ")) <= allowed, "axiom check for " + name)
    print("PASS", path, len(reports), "root axiom reports")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--core", action="store_true", help="only the Lean core computations")
    ap.add_argument("--direct", action="store_true", help="use an existing Mathlib LEAN_PATH")
    args = ap.parse_args()
    check_nodes()
    version = subprocess.check_output(["lean", "--version"], cwd=ROOT, encoding="utf8").strip()
    print(version)
    require("version 4.37.0," in version, "use lean-toolchain")
    verify("IntegerChecks.lean", [], 14, set())
    if not args.core:
        verify("Curvature.lean", [] if args.direct else ["lake", "env"], 9,
               {"propext", "Classical.choice", "Quot.sound"})


if __name__ == "__main__":
    main()
