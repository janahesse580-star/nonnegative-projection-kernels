"""Independent checks on the sharp right endpoint and the PSD ball witness.

The right-endpoint profile is constructed in physical space. Its shift
energy is computed from its Fourier transform via the differential equation.
Results from the two quadratures are diagnostics only.
"""
from math import gamma, log, pi, sqrt, exp, expm1, log1p
import numpy as np
from scipy.optimize import brentq
from scipy.special import betainc, jv, hyp0f1, roots_legendre


def check(test, message):
    if not test:
        raise ArithmeticError(message)


def volume(n):
    return pi**(n/2)/gamma(1+n/2)


def root(m):
    # Locate the first frequency from a sign change of the radial derivative.
    def fn(t):
        return hyp0f1(1+m/2,-t*t/4)
    for step in range(1,300):
        if fn(step/8)<0:
            return brentq(fn,(step-1)/8,step/8,xtol=1.e-14)
    raise ArithmeticError("no Neumann mode")


def radial(m,j):
    t,w=roots_legendre(84)
    t=(1+t)*.5
    w=w*.5*m*t**(m-1)
    den=hyp0f1(m/2,-j*j/4)
    phi=hyp0f1(m/2,-(j*t)**2/4)/den
    g=1-phi
    dg=j*t/m*hyp0f1(1+m/2,-(j*t)**2/4)/den
    check(min(g)>-1.e-11 and abs(jv(m/2,j))<1.e-11,"radial mode")
    norm=w@(g*g)
    grad=w@(dg*dg)
    check(max(abs(w@g-1),abs(norm-(1+m/2)),abs(grad-m/2))<1.e-10,
          "wrong physical-space normalization")
    return norm,grad


def spectrum(m,j,order):
    t,w=roots_legendre(order)
    x=pi*(np.arange(640)[:,None]+.5*(1+t[None,:]))
    # Variable x = j*sqrt(a)*|xi|. The removable zero at x=j
    # is not a node for any of the inputs below.
    check(np.min(abs(x-j))>1.e-8,"Bessel node too close to removable zero")
    density=m*jv(m/2,x)**2/(x*(1-(x/j)**2)**2)
    weight=density*(pi/2)*w[None,:]
    return (x/j).ravel(),weight.ravel()


def scaled(k,m,j,eps,pair,norm):
    N=k+m
    x,w=pair
    z=.5*(N+2)*eps*x*x
    # Kummer-normalized ball multiplier.  Avoid loss at the origin.
    d=1-hyp0f1((N+2)/2,-z)
    small=z<.01
    v=z[small]
    term=2*v/(N+2)
    total=term.copy()
    for n in range(2,9):
        term*=-v/(n*(N/2+n))
        total+=term
    d[small]=total
    check(np.all(np.isfinite(d)),"nonfinite ball multiplier")
    obs=float(np.sum(w*d))/eps
    C=volume(N)/(volume(k)*volume(m))*(sqrt(2*(N+2))/j)**m
    near=norm-eps*obs
    ratio=(norm-obs)/(1-C*eps**(m/2)*near)
    return ratio,C


def right():
    print("m k      root        coefficient       relative trial for eps=1e-2,1e-4,1e-6")
    for m in [1,2,3,6,10]:
        j=root(m)
        norm,grad=radial(m,j)
        tests=[spectrum(m,j,n) for n in [24,34]]
        for x,w in tests:
            check(abs(w.sum()-norm)<1.e-9 and
                  abs(np.sum(w*x*x)-grad)<1.e-6,"Fourier moments")
        for k in [0,1,m+2]:
            col=[]
            for eps in [1.e-2,1.e-4,1.e-6]:
                a,C=scaled(k,m,j,eps,tests[0],norm)
                b,C=scaled(k,m,j,eps,tests[1],norm)
                check(abs(a-b)<1.e-7,"right quadrature disagreement")
                col.append(b)
            check(1<=col[-1]<1.003 and col[0]>col[1]>col[2],"right limit")
            if k>0:
                wrong=col[-1]*((k+m+2)/(m+2))**(m/2)
                check(abs(wrong-1)>.1,"incorrect full-dimensional variance")
            print(f"{m:2d} {k:2d} {j:11.7f} {C:15.9f}",*(f"{b:.7f}" for b in col))
    print("15 right-endpoint tests passed. Wrong variance rejected.")


def witness():
    # Difference of independent uniform unit balls by their overlap.
    # The input balloon radius for separation 2 is 1+2h.
    print("Uniform-ball witness, ratios of exact tail to leading term")
    t,w=roots_legendre(128)
    v=(1+t)/2
    for n in [1,2,3,5,8,16]:
        alpha=(n-1)/2
        c=2**(n-2)*gamma(n/2)/(sqrt(pi)*gamma((n+1)/2))
        if n==1:
            wrong=2**(n-2)*gamma(n/2)/(sqrt(pi)*gamma(1+n/2))
            check(abs(c-.5)<1.e-14 and abs(wrong-.5)>.05,"direction law")
        p=alpha+2
        lead=n*n*c*4**p/(p*(p-1))
        col=[]
        for h in [1.e-3,1.e-5,1.e-7]:
            delta=2*h/(1+2*h)
            y=v*delta
            prob=(n*2**n*delta*.5*
                  (w @ ((1-y)**(n-1)*betainc(alpha+1,.5,y*(2-y)))))
            col.append(prob/(h**p*lead))
        check(abs(col[-1]-1)<1.e-5 and col[-1]>col[1]>col[0],"PSD witness")
        print(f"{n:2d}",*(f"{x:.7f}" for x in col))
    print("6 overlap-integral checks passed.")


if __name__=="__main__":
    right()
    witness()
