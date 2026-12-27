"""Independent checks of exact horizontal reduction.

Angular/radial quadrature tests a complex-order multiplier. A second
calculation solves for a constant field by integration in the original
ball volume fraction, then tests the convolution identity and its first
correction. A discrete Gaussian matrix checks the loss inequality.
These are deterministic numerical diagnostics. No dimension threshold
or analytical theorem is inferred from a finite computation.
"""
from math import log, log1p, sqrt, exp, expm1, pi
import mpmath as mp
import numpy as np
from scipy.special import roots_jacobi, hyp0f1
from scipy.integrate import quad
from scipy.optimize import brentq

mp.mp.dps = 50
rejected = []


def check(ok, msg):
    if not ok:
        raise AssertionError(msg)


def reject(name, would_pass):
    check(not would_pass, "undetected mutation " + name)
    rejected.append(name)


def multiplier_checks():
    worst = 0.
    count = 0
    for m, k in ((31, 1), (32, 6), (37, 15), (48, 32), (77, 9),
                 (36, 80), (128, 65)):
        x, w = roots_jacobi(112, m/2, k/2-1)
        w = w/w.sum()
        u = (x+1)/2
        d = -m/2*np.log1p(-u)
        for tau in (0., 0.19, -0.51):
            z = mp.mpc(1+(m+k)/2, -m*tau/2)
            phi = mp.beta(k/2, z-k/2)/mp.beta(k/2, 1+m/2)
            for r0 in (.2, 1.25, 2.75, 4.50):
                r = sqrt(m+k+2)*r0
                numeric = (w * np.exp(1j*tau*d)) @ hyp0f1(k/2, -r*r*u/4)
                arg = -mp.mpf(r)**2/4
                y = mp.hyp0f1(z, arg)
                diff = abs(numeric-complex(phi*y))
                worst = max(worst, diff)
                check(diff < 3e-11, "spherical integral")
                # Direct derivative of the normalized power series.
                yp = -r/(2*z)*mp.hyp0f1(z+1, arg)
                check(abs(y)**2+abs(yp)**2 <= 1, "energy")
                if (m, k, tau, r0) == (37, 15, .19, 1.25):
                    for name, wrong in (("order", z-.5), ("phase", z.conjugate())):
                        mutant = complex(phi*mp.hyp0f1(wrong, arg))
                        reject(name, abs(numeric-mutant) < 3e-11)
                count += 1
    print(f"radial integral and energy: {count} checks, max abs error {worst:.3e}")


def gap_checks():
    """Full-rank positive Gaussian Gram matrices, with mixed signs."""
    count = 0
    for n in (7, 17, 32):
        x = np.arange(n, dtype=float)
        b = np.cos(x*1.32)*5+np.sin(x*3.459)
        h = 1.5+np.sin(x*.11)
        h /= np.linalg.norm(h)
        matrix = np.exp(-.5*(x[:, None]-x[None, :])**2)/sqrt(2*pi)
        for tau in (.01, .25, 1., 2.5, 5.):
            g = h * np.exp(1j*tau*b)
            diff = (g.conj() @ matrix @ g).real
            summ = (g @ matrix @ g).real
            sine = h*np.sin(tau*b)
            check(diff >= summ-1e-14, "sum versus difference")
            check(abs(diff-summ-2*sine @ matrix @ sine) < 2e-14, "sine")
            if (n, tau) == (17, 1.):
                reject("sign of sine loss", diff <= summ+1e-14)
            count += 1
    print(f"positive Gaussian comparison: {count} checks")

def scalar(m, k, s):
    nu = m*k/(m+k)
    q = 1+s
    y0 = m/2*log1p(k/m)

    def hard(x):
        if x <= -y0:
            return 0.
        return exp(-x+(k/2)*log1p(-(m/k)*expm1(-2*x/m)))

    def radial(x):
        # Given d<L, normalize uniform Lebesgue measure there.
        # z is minus log of the fraction of the k-ball volume.
        ell = expm1(2*(y0+x)/m)

        def integrand(z):
            gap = m/2*log1p(ell*(-expm1(-2*z/k)))
            psi = -expm1(-s*gap)/s if s else gap
            return exp(-z)*psi

        return quad(integrand, 0., 160., epsabs=1e-13, epsrel=1e-13)[0]

    loc = brentq(lambda x: radial(x)-1/q, -min(2., y0*.9), 10., xtol=1e-12)
    # This route integrates the convolution of the hard envelope instead.
    via_hard = quad(lambda y: exp(-q*y)*hard(loc-y), 0., min(y0+loc, 160.),
                    epsabs=1e-12, epsrel=1e-12)[0]
    via_ball = hard(loc)*radial(loc)
    check(abs(via_hard-via_ball) < 3e-11, "convolution at scalar maximum")
    check(abs(q*via_ball-hard(loc)) < 3e-11, "stationarity")
    ratio = (1-q*via_ball)*nu*q**2
    if (m, k, s) == (32768, 32768, 2.):
        reject("missing square in the correction", abs(ratio/q-1) < .05)
    return loc, ratio


def scalar_checks():
    print("constant fields: m k s | L-y0 | q^2*nu*(1-q*B*value) [limit 1]")
    for m, k in ((12, 1), (32, 32), (512, 32), (32, 512),
                 (1024, 1024), (65536, 1024), (1024, 65536), (32768, 32768)):
        for s in (-.5, 0., 2.):
            x, ratio = scalar(m, k, s)
            print(f"{m:6d} {k:6d} {s:5.1f} | {x:.9f} | {ratio:.9f}")
            if min(m, k) >= 1024:
                check(abs(ratio-1) < .10, "next-order diagnostic")


if __name__ == "__main__":
    multiplier_checks()
    gap_checks()
    scalar_checks()
    print("mutations rejected:", ", ".join(rejected))
