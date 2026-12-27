"""A nonconstant fixed-k check, with no optimization over fields.

The horizontal dimension is one. The labels alternate between two
constants on intervals of length two, with normalized large-box weights.
The three pair frequencies below are exact for 0 <= displacement <= 2.
A Laplace transform with 1F1 is compared with direct angular integration.
"""
from math import exp, expm1, sqrt, log, log1p
import numpy as np
import mpmath as mp
from scipy.special import roots_legendre
from frontiers import log_radii, check

PAIRS = [(0.375, 0.375, .5, -.25),
         (-0.25, -0.25, .5, -.25),
         (0.375, -0.25, 0., .5)]


def prediction(beta):
    mp.mp.dps = 48
    b = mp.mpf(beta)
    q = 1+2*b
    theta = -b/(1+b)
    S = 2*(1+b)/q
    mu2 = S**(2*b)/q**2
    base = geom = angle = mismatch = mp.mpf(0)
    for left, right, p0, p1 in PAIRS:
        h = mp.mpf(left+right)
        ell = mp.mpf(left-right)/2
        R = mp.sqrt(1-h)
        weight = mp.exp(h/2)

        def moment(z, n=0):
            def f(d):
                return R**(d+1)/(d+1)*mp.hyp1f1(1, mp.mpf(d+3)/2, -z*R**2)
            return p0*f(2*n)+p1*f(2*n+1)

        def transform(z):
            return S**(2*z)*((1+b)/((1+z)*(1+b+z)))**2*moment(z)

        def derivative(n):
            if not b:
                return mp.diff(transform, 0, n+1)/(n+1)
            return mp.diff(lambda z: (transform(z)-transform(0))/z, b, n)

        base += weight*((moment(0)-moment(b))/(2*b) if b else -mp.diff(moment,0)/2)
        geom += weight*(moment(b)-2*moment(b,1)+moment(b,2))/4
        Rb = (-(1+3*b)*derivative(1)-q*(1+q)/4*derivative(2)
              + transform(b)/(1-theta)*(1/(1+b)**2+1/q**2))
        angle += weight*Rb/(2*mu2)
        mismatch += weight*moment(b)*ell**2/(1-theta)
    return np.array(list(map(float,(base, geom, angle, mismatch))))


def measured(m, b, n):
    theta = -b/(1+b)
    logmu2 = 2*(b*log(2*(1+b)/(1+2*b))-log1p(2*b))
    mu2 = exp(logmu2)
    g0 = expm1(logmu2)/b if b else 2*(log(2)-2)
    logs, p = log_radii(b, n)
    sums = logs[:, None]+logs[None, :]
    r0, wr = roots_legendre(n)
    total = np.zeros(2)
    for a, c, p0, p1 in PAIRS:
        h = a+c
        # In signed coordinates the norm ratio contributes a-c to
        # the difference of the two logarithmic volume coordinates.
        coshterm = (2*m/(1-theta) *
                    np.sinh((logs[:,None]-logs[None,:]+a-c)/(2*m))**2)
        R = sqrt(1-m*expm1(h/m))
        check(R<2, "pair overlap formula used outside its range")
        for t, weight in zip((r0+1)*R/2, wr*R/2):
            v = (h-m*log1p((1-t*t)/m))/2
            check(v<0, "unselected pair")
            ordinary = -expm1(2*b*v)/(2*b) if b else -v
            end = coshterm-m*np.expm1(-(sums+2*v)/m)
            integ = np.zeros_like(end)
            for x, w in zip(r0, wr):
                change = (1-theta)/m*end*((x+1)/2)
                arg = -change*(2*theta+change)/(1-theta**2)
                check(np.all(arg>-1), "angular node outside the open interval")
                integ += w*np.exp((m-3)/2*np.log1p(arg))
            angle = p @ (integ*end/2) @ p
            actual = (g0-angle)/(2*mu2)
            total += exp(h/2)*weight*(p0+p1*t)*np.array([ordinary,actual])
    return total


def main():
    for b in (-.25, 0., .5):
        Q,J,A,L = prediction(b)
        target = np.array([J,J+A+L])
        print(f"b={b:+.2f} Q={Q:.10f} geometry={J:.10f} angular={A:.10f} mismatch={L:.10f}")
        print("  m      geom.obs   total.obs  geom.error  total.error order.change")
        last = -1.
        for m in (4096, 32768, 262144):
            low = m*(Q-measured(m,b,28))
            val = m*(Q-measured(m,b,38))
            change = max(abs(val-low))
            err = val-target
            print(f"{m:7d} {val[0]:11.7f} {val[1]:11.7f} {err[0]:+10.2e} "
                  f"{err[1]:+11.2e} {change:10.2e}", flush=True)
            check(change<1.e-5 and np.all(np.isfinite(val)), "angular quadrature")
            check(last<Q-val[0]/m<Q, "geometric monotonicity")
            last = Q-val[0]/m
        check(abs(err[0])<1.e-4 and abs(err[1])<.003, "last correction")
        check(abs(err[1]+L)>.005, "missing scale mismatch went undetected")
        check(abs(err[1]+J)>.005, "missing geometry went undetected")
    print("9 fixed-k checks passed. Both omissions rejected at all endpoints.")


if __name__ == "__main__":
    main()
