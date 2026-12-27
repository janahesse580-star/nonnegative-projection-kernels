"""Cross-check the next support correction by two different calculations.

The analytic calculation differentiates the transform of the logarithmic
radial variable. The numerical one uses the exact angles of two independent
points, with horizontal displacements uniform in the optimal retained ball.
The latter uses moving.difference and horizontal.scalar. The calculation
is deterministic floating arithmetic, not interval verification.
"""
from math import expm1, log1p, log, exp
import mpmath as mp
import numpy as np
from scipy.special import roots_laguerre
from frontiers import check
from moving import difference
from horizontal import scalar


def coefficients(power, large):
    """Return the full analytic coefficient plus two deliberately wrong ones."""
    b = mp.mpf(power)
    q = 1+2*b
    th = -b/(1+b)
    S = 2*(1+b)/q
    mu2 = S**(2*b)/q**2
    ts = -mp.log(q)/(2*b) if b else -mp.mpf(1)

    def transform(z):
        v_factor = 1/(1+2*z) if large else mp.exp(2*z*ts)
        return S**(2*z)*((1+b)/((1+z)*(1+b+z)))**2 * v_factor

    def derivative(n):
        if b == 0:
            return mp.diff(transform, 0, n+1)/(n+1)
        return mp.diff(lambda z: (transform(z)-1)/z, b, n)

    linear = -(1+3*b)*derivative(1)
    quadratic = -q*(1+q)/4*derivative(2)
    angular = transform(b)/(1-th)*(1/(1+b)**2+1/q**2)
    scale = q/(2*mu2)
    return tuple(map(float, (scale*(linear+quadratic+angular),
                             scale*(linear+quadratic), scale*(linear+angular))))


def observed(m, k, b, order):
    theta = -b/(1+b)
    q = 1+2*b
    logmu = b*log(2*(1+b)/q)-log(q)
    if k:
        shift, _ = scalar(m, k, 2*b)
        ell = expm1(log1p(k/m)+2*shift/m)
        z, w = roots_laguerre(order)
        # Conditional on a retained horizontal edge, W times exp(v)
        # is constant in the ball. Use minus log relative ball volume z.
        v = -m/2*np.log1p(ell*(-np.expm1(-2*z/k)))
    else:
        v = np.array([-log(q)/(2*b) if b else -1.])
        w = np.ones(1)
    actual = difference(m, theta, b, order, v)
    ideal = np.expm1(2*logmu+2*b*v)/b if b else 2*(log(2)-2+v)
    return m*q/(2*exp(2*logmu))*(w @ (actual-ideal))


if __name__ == "__main__":
    print("b       k     m | analytic correction | observed | error | order change")
    for b in (-.25, 0., .5):
        for large in (False, True):
            exact, no_cosh, no_curve = coefficients(b, large)
            for m in (512, 4096, 32768, 262144, 2097152):
                k = m if large else 0
                lo = observed(m, k, b, 34)
                val = observed(m, k, b, 46)
                print(f"{b:+.2f} {k:6d} {m:6d} | {exact:+.9f} | "
                      f"{val:+.9f} | {val-exact:+.2e} | {val-lo:+.2e}", flush=True)
                check(abs(val-lo) < 1e-5, "change of angular order")
            check(abs(val-exact) < .003, "last correction")
            check(abs(val-no_cosh) > .01, "omitting cosh was not detected")
            check(abs(val-no_curve) > .01, "omitting curvature was not detected")
    print("30 numerical checks. Both missing-term mutations rejected at all 6 endpoints.")
