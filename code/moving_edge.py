"""Diagnostic for the two moving left-endpoint tests.

The output is normalized by the leading values in the moving limits.
No asymptotic cap substitute is used to evaluate a finite-dimensional test.
The radial integrations truncate the log variables at 48. This is floating
point validation, not an interval bound on the omitted tails.
"""
from math import exp, expm1, log1p, log, sqrt
import numpy as np
from scipy.special import betainc, roots_legendre


def check(cond, msg):
    if not cond:
        raise ArithmeticError(msg)


def correction(x, alpha):
    # Under 4 t(1-t)=x*y, the beta integral is proportional to
    # x^alpha times E[(1-x*Y)^(-1/2)] for Y~Beta(alpha,1).
    # x < .13 on the retained grids. Evaluate 25 terms by Horner.
    coeff = [1.]
    for j in range(1, 25):
        coeff.append(coeff[-1]*(1-.5/j)*(alpha+j-1)/(alpha+j))
    r = coeff[-1]
    for c in reversed(coeff[:-1]):
        r = c+x*r
    return r


def cap(m, b, z, l, lp):
    # Return angular probability divided by the cap at -b/(1+b).
    # Keep the tiny change of the cosine separate from its reference.
    a, alpha = b/(1+b), (m-1)/2
    r = (1+a)/(1+b)
    Y = (z+2*b*log1p(1/(1+2*b))-l-lp)/(b*m)
    delta = (2*np.sinh((l-lp)/(2*b*m))**2 -
             (1+a)*np.expm1(-Y))
    shift = delta*(2*a-delta)/r
    v = np.maximum((1+shift)*r, 0.)
    check(np.max(v)<.13 and np.min(a-delta)>0., "wrong beta branch")
    return (np.where(shift > -1,
                     np.exp(alpha*np.log1p(np.maximum(shift,-.999999999999))),
                     0.)*correction(v,alpha)/correction(r,alpha))


def grid(n):
    t, w = roots_legendre(n)
    return 24*(1+t), 24*w


def ratio(m, b, n, k):
    s = 2*b
    l, w = grid(n)
    weight = (1+b)/b**2*np.exp(-l/b)*(-np.expm1(-l))*w
    def radial(t):
        a = cap(m,b,1-t,l[:,None],l[None,:])
        return weight @ (a @ weight)
    scale = exp(2)*(-expm1(-1/s))/s
    plain = radial(0.)
    # t=s(y0-d) on the retained horizontal ball.
    t = l
    X = -np.expm1(2*t/(s*m))*m/k
    check(np.min(X)>-1., "horizontal support")
    density = np.exp(2*t/(s*m)+(k/2-1)*np.log1p(X))
    integrated = np.dot(w*density, np.array([radial(z) for z in t]))
    return np.array([scale/plain, scale/integrated])


def check_angle():
    # A direct law-of-cosines and beta-CDF check in a representable case.
    m,b = 256,16.
    alpha=(m-1)/2
    lam=sqrt(2*(1+b)/(1+2*b))
    S=2*(1+b)/(1+2*b)
    q=betainc(alpha,alpha,1/(2*(1+b)))
    worst=0.
    for z,l,lp in [(1,0.,0.),(1,1.2,2.8),(-10,4,1.5),(-30,7,4)]:
        r,t=[lam*(S*exp((z/2-y)/b))**(1/m) for y in [l,lp]]
        cos=(r*r+t*t-4)/(2*r*t)
        value=betainc(alpha,alpha,(1+cos)/2)/q
        err=abs(cap(m,b,z,l,lp)/value-1)
        check(np.isfinite(err) and err<1.e-10,"angular law check")
        worst=max(worst,err)
    print("Direct cosine/Beta comparison, four relative errors below 1e-10")


def reference(b):
    # As m and k grow FIRST with b fixed, the retained horizontal
    # displacement has an exponential edge density in y, not a constant.
    s=2*b
    mu2=exp(s*log1p(1/(1+s)))/(1+s)**2
    v=exp(1)*(-expm1(-1/s))/(s*mu2)
    return np.array([v,v*(1+1/s)])


def main():
    check_angle()
    print("m b k    scaled free    scaled horizontal    order change   intermediate error")
    failures=[]
    fixed_errors=[]
    for m in [256,4096,65536]:
        for b,k in ([(16.,m)] if m>256 else [])+[(sqrt(m),m),(float(m*m),m*m),(1.e30,m)]:
            t1=ratio(m,b,48,k)
            t2=ratio(m,b,72,k)
            delta=max(abs(t1-t2))
            reference_error=max(abs(t2-reference(b)))
            print(f"{m:5d} {b:.4g} {k:10d} {t2[0]:.8f} {t2[1]:.8f} {delta:.1e} {reference_error:.3e}")
            check(np.all(np.isfinite(t2)) and delta<2.e-7, "integration")
            check(reference_error<.04, "finite-b reference")
            if b==16:
                fixed_errors.append(reference_error)
            if max(abs(t2-1))>=.15:
                failures.append((m,b,k))
            if m==65536 and b!=16:
                check(max(abs(t2-1))<.015, "terminal comparison")
                check(abs(t2[1]*2*b-1)>1, "wrong horizontal prefactor")
                check(abs(t2[0]*exp(-1)-1)>.4, "lost cap shift")
    check(failures==[(256,16.,256)], "previous failure not reproduced")
    print("Reproduced original 0.15 test FAIL at", failures)
    check(fixed_errors[0]>fixed_errors[1]>fixed_errors[2] and fixed_errors[2]<.001,
          "fixed b scaling")
    print("11 finite-b comparisons and 3 moving endpoints passed.")
    print("Wrong power and cap shift rejected.")


if __name__=="__main__":
    main()
