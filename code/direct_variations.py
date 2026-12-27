"""Direct periodic tests for the low-dimensional improvement.

A radial root is found for every phase and direction. The integrated
profiles are the original ones, with their moving cutoffs. No Bessel
expansion is used in quadrature. The finite differences are diagnostic.
"""
from math import pi, cos, sin, sqrt, log, exp, expm1
import numpy as np
from scipy.optimize import brentq
from scipy.special import roots_legendre, j0, j1


def require(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def radial_integral(k, u, z, order, m=None, s=None, L=None):
    """Return the mean change from z=0 after dividing out the base weight.

    With m specified the measure is uniform in the hard horizontal ball.
    With s specified use the planar Gaussian soft problem, divided by A(L).
    """
    phi = (np.arange(12)+.25)*pi/6
    direction = (np.array([-1., 1.]) if k == 1 else
                 np.cos(2*pi*np.arange(2*order)/(2*order)))
    phase = phi[:, None]
    h = np.cos(phase)
    wave = u*direction
    if m is not None:
        def equation(t):
            y = h+np.cos(phase+t*wave)
            # Original admissibility test r^2 + (b+b')^2 <= 1.
            return (t-1)*(t+1)+(z*y/k)*(1+z*y/(4*m))
    else:
        def equation(t):
            return L*(t-1)*(t+1)-z*(h+np.cos(phase+t*wave))
    lo, hi = .99, 1.01
    require((equation(lo) < 0).all() and (equation(hi) > 0).all(), "bracket")
    for _ in range(50):
        mid = (lo+hi)*.5
        ok = equation(mid) < 0
        lo = np.where(ok, mid, lo)
        hi = np.where(ok, hi, mid)
    T = .5*(lo+hi)
    require(np.max(abs(equation(T))) < 1.e-13, "endpoint")
    w, weights = roots_legendre(order)
    total = 0.
    # Integrate the weights from zero to their perturbed endpoints.
    for v, wt in zip((w+1)/2, weights/2):
        t = v*T
        hp = np.cos(phase+wave*t)
        if m is not None:
            change = np.expm1(k*np.log(T)+m*.5*(np.log1p(z*h/m)+np.log1p(z*hp/m)))
        else:
            shift = z*(h+hp)
            gap = L*(1-t*t)+shift
            require(gap.min() > 0, "nonpositive gap")
            change = (-T**k*np.exp(-shift)*np.expm1(-s*gap)
                      + expm1(-s*L*(1-v*v)))/s
        total += wt*k*v**(k-1)*np.mean(change)
    return total


def richardson(fn, z):
    a, b = fn(z)/z**2, fn(z/2)/(z/2)**2
    return (4*b-a)/3


def hard():
    print("Hard problem, z^2 coefficients, m k predicted integrated difference")
    for k, u in [(1, 7*pi/2), (2, 200.)]:
        j, jp = (cos(u), -sin(u)) if k == 1 else (j0(u), -j1(u))
        for m in (1, 2, 17, 4096):
            val = ((u-k*k/u)*jp - (k+2+k/m)*j-2-3*k/m)/(8*k)
            res = richardson(lambda z: radial_integral(k,u,z,184,m=m), .00008)
            print(f"{m:5d} {k:2d} {val:+.9f} {res:+.9f} {res-val:+.2e}",flush=True)
            require(abs(val-res)<2e-6 and res>1/6, "hard variation")
            require(abs(val-u*jp/(8*k)-res)>.1, "boundary derivative omission")
    print("8 hard variations checked; missing derivative rejected")


def soft():
    print("Gaussian plane, s V_formula V_direct difference")
    for s in (6., 6.75, 7., 8., 16., 32., 128.):
        q = 1+s
        S = brentq(lambda y: -q*expm1(-y)-y, 1., q+1, xtol=2.e-14)
        L = S/s
        u = 12.
        t, wt = roots_legendre(104)
        y = (t+1)/2
        inside = wt @ (np.exp(-S*y)*j0(u*np.sqrt(1-y)))/2
        val = s*((1+j0(u))/L-1) + 2*j1(u)/u - q*q*inside
        res = 2*s*richardson(lambda z: radial_integral(2,u,z,64,s=s,L=L), .0004)
        print(f"{s:6.2f} {val:+.9f} {res:+.9f} {res-val:+.2e}", flush=True)
        require(abs(val-res)<1.e-5, "planar variation")
        require((val>0)==(s>=6.75), "wrong sign at a prescribed input")
        # Omitting y>1 in the extension to a full Laplace integral
        # would miss the explicitly positive correction below.
        if s == 6.75:
            require(val-q*q/S*exp(-S+36/S)<0, "extended integral tail deletion")
    print("7 planar variations checked; missing Laplace tail rejected")


if __name__ == "__main__":
    hard()
    soft()
