"""Independent ball-arithmetic enclosures for the four entries in Part VII.

Use with python-flint 0.9.0. All error bounds, including contour bounds,
are evaluated with real balls. The input fractions are exact. No network.
"""
from __future__ import annotations
from fractions import Fraction as F
import argparse
from functools import lru_cache
from flint import arb as R, ctx

TARGET = {32: "0.701467787", 128: "0.677466367",
          512: "0.669597888", 2048: "0.667417648"}


def r(v):
    if isinstance(v, F):
        return R(v.numerator) / v.denominator
    return R(v)


def guard(test, message):
    if not test:
        raise ArithmeticError(message)


@lru_cache(None)
def unit_rule(n):
    rule = [R.legendre_p_root(n, i, weight=True) for i in range(n)]
    guard(sum(w for _, w in rule).contains(2), "Legendre normalization")
    return [((x + 1) / 2, w / 2) for x, w in rule]


def contour(m, coef, a, b, c, d, dim):
    """Bound the integrand when one variable traverses its Bernstein
    ellipse of parameter 2 and the other remains real. A rectangle
    covering the ellipse suffices. Return None if subdivision is needed.
    """
    a, b, c, d = map(r, (a, b, c, d))
    sc, wc = (a + b) / 2, (c + d) / 2
    sr, wr = (b - a) * 5 / 8, (d - c) * 5 / 8
    # For z in a complex disk |z|<=B, |sinh z|<=sinh B.
    if dim == 0:
        base = coef * (sc / m).exp()
        variation = (base * ((sr / m).exp() - 1)
                     + sr * d / m * (((sc + sr) * d / m).sinh()))
        low = base - (sc * d / m).cosh() - variation
        high = base - (sc * c / m).cosh() + variation
        pos = R(0).max(sr - sc)
        weight = 9 * (sc + sr) * (sr - sc).exp() * (1 + (pos / 2).exp())**2
    else:
        variation = wr * b / m * ((wc + wr) * b / m).sinh()
        # x(s,wc) increases in real s, since coef>1 and wc<=1.
        low = coef * (a / m).exp() - (a * wc / m).cosh() - variation
        high = coef * (b / m).exp() - (b * wc / m).cosh() + variation
        pos = R(0).max(wc + wr - 1).max(wr - wc)
        weight = 9 * b * (-a).exp() * (1 + (b * pos / 4).exp())**2
    if not (low > variation and high < 1):
        return None
    # x in [low,high]+i[-variation,variation], z=1-x^2.
    A = low**2 - variation**2
    z_bound = ((1 - A)**2 + (2 * high * variation)**2).sqrt()
    # Integral representation for incomplete beta, denominator >= (8/9)^n/n.
    return weight * (z_bound * 9 / 8) ** (R(m-1)/2) / A.sqrt()


def panels(m, coef, a, b, c, d, depth=0):
    guard(depth < 18, "subdivision budget exceeded")
    ms = contour(m, coef, a, b, c, d, 0)
    mw = contour(m, coef, a, b, c, d, 1)
    if ms is None:
        e = (a + b) / 2
        yield from panels(m, coef, a, e, c, d, depth + 1)
        yield from panels(m, coef, e, b, c, d, depth + 1)
    elif mw is None:
        e = (c + d) / 2
        yield from panels(m, coef, a, b, c, e, depth + 1)
        yield from panels(m, coef, a, b, e, d, depth + 1)
    else:
        yield a, b, c, d, ms, mw


def certify(m, order=40, bits=160, verbose=False):
    ctx.prec = bits
    unit_rule.cache_clear()
    coef = R(4)/3 * (-2*R(3).log()/m).exp()
    guard(coef > 1, "cap orientation")
    n = R(m-1)/2
    L = F(29, 2) if m == 32 else F(26)
    guard(coef*(r(L)/m).exp() < 2, "threshold crosses endpoint")
    def inc(z):
        # Positive integral for the conditional angular probability.
        return z.beta_lower(n, R(1)/2)
    normal = inc(R(8)/9)
    guard(normal > 0, "beta denominator")
    def ratio(s, w):
        x = coef * (s/m).exp() - (s*w/m).cosh()
        guard(x > 0 and x < 1, "angular range")
        return inc(1-x*x) / normal

    tail = 9*(r(L)+1)*(-r(L)).exp()*ratio(r(L), R(1))
    rule = unit_rule(order)
    q, err, npanels = R(0), R(0), 0
    for a,b,c,d,ms,mw in panels(m, coef, F(0), L, F(0), F(1)):
        width, height = r(b-a), r(d-c)
        # Uniform Chebyshev truncation through degree 2N-1, times
        # the two norms (probability integral and positive rule).
        err += width * height * (ms+mw) * 4 / R(2)**(2*order-1)
        value = R(0)
        for ss, sw in rule:
            s = r(a) + width*ss
            z = 9*s*(-s).exp()
            for ww, wt in rule:
                w = r(c) + height*ww
                radial = (1-(-s*(1+w)/4).exp())*(1-(-s*(1-w)/4).exp())
                value += sw*wt*z*radial*ratio(s,w)
        q += width*height*value
        npanels += 1
        if verbose:
            print(f"  cell [{a},{b}] x [{c},{d}] bounds {ms.str(5)}, {mw.str(5)}")
    denominator = q + R(0, err.upper()) + R(0).union(tail)
    guard(denominator > 0, "integral not separated from zero")
    answer = R(1) / (2 * denominator)
    target = R(TARGET[m])
    half = R(1)/2_000_000_000
    guard(abs(answer - target) < half, f"rounding unverified {m}: {answer}")
    guard(abs(answer-(target+R(1)/1_000_000_000)) > half, "mutant not separated")
    print(f"m={m} order={order} bits={bits} cells={npanels}")
    print(f"  T/Q quadrature {q.str(24)}")
    print(f"  analytic error <= {err.upper().str(9)}; omitted tail <= {tail.upper().str(9)}")
    print(f"  bound Q(1-P)/T {answer.str(22)}; rounds to {TARGET[m]}: PASS", flush=True)
    return answer


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--m", nargs="+", type=int, choices=TARGET, default=list(TARGET))
    parser.add_argument("--order", type=int, default=40)
    parser.add_argument("--bits", type=int, default=160)
    parser.add_argument("--verbose", action="store_true")
    args = parser.parse_args()
    for dim in args.m:
        certify(dim, args.order, args.bits, args.verbose)
