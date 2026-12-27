"""Compare enclosures at two precisions and test the refusal path.

Reads only the bundled Python module. No prior output file is assumed.
The quadrature orders and ball precisions are fixed in this script.
"""
from contextlib import redirect_stdout
from io import StringIO
from certify_table import TARGET, certify, guard


def main():
    try:
        certify(32, order=8, bits=192)
    except ArithmeticError as exc:
        msg = str(exc)
        guard(msg.startswith(("integral not separated from zero",
                              "rounding unverified")), "unexpected reason: "+msg)
        print("inadequate order 8 rejected:", msg.split(":")[0])
    else:
        raise AssertionError("order 8 was expected to be inconclusive")
    for m in TARGET:
        with redirect_stdout(StringIO()):
            a = certify(m, order=40, bits=160)
        b = certify(m, order=48, bits=192, verbose=True)
        guard(a.overlaps(b), f"disjoint enclosures at m={m}")
        print("  overlap with 40/160: PASS", flush=True)
    print("All four comparisons and the low-order rejection passed.")


if __name__ == "__main__":
    main()
