"""Enclose a sufficient threshold for nonconstant fields by exact arithmetic.

Only rational operations are used. The elementary Taylor inequalities
for exp(-x) give the upper and lower polynomials (x >= 0). No assertion
about the behavior on the lower side of the threshold is made.
"""
from fractions import Fraction as F
from math import floor, ceil


def check(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def bound(s, order):
    # Integral of the exponential Taylor polynomial on [0, 1].
    s = F(s)
    term = total = F(1)
    for j in range(1, order+1):
        term *= -2*s/(2*j+1)
        total += term
    return total


def sign(s):
    lo = (1+s)*bound(s, 63)-1
    hi = (1+s)*bound(s, 64)-1
    check(lo <= hi, "wrong Taylor parity")
    if lo > 0:
        return 1
    if hi < 0:
        return -1
    raise ArithmeticError("interval too wide to decide sign")


if __name__ == "__main__":
    check(bound(1, 3) == F(11, 21), "lower polynomial at 1")
    check(bound(2, 6) == F(44123, 135135), "upper polynomial at 2")
    check(2*(F(1, 3)-bound(2, 6)) > F(18, 512*3), "n=256 using pi>3")
    a, b = F(1), F(2)
    for _ in range(60):
        c = (a+b)/2
        if sign(c) > 0:
            a = c
        else:
            b = c
    check(sign(a) == 1 and sign(b) == -1, "threshold bracket")
    check(b-a == F(1, 2**60), "precision")
    scale = 10**16
    left = F(floor(a*scale), scale)
    right = F(ceil(b*scale), scale)
    check(sign(left) == 1 and sign(right) == -1, "decimal bracket")
    print("s_threshold in", a, b)
    print("width =", b-a)
    print(f"decimal bracket: {int(scale*left)} / 10^16 < s < {int(scale*right)} / 10^16")
    print("exact rational checks passed; n=256 suffices for s=2")
