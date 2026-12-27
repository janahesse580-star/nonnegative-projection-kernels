"""Two independent horizontal quadratures and a simultaneous transition.

This checks the two factors in the asymptotic decomposition separately.
It does not maximize over arbitrary measurable fields at finite n.
The normal factor is computed from the original finite ball, using the
same routine as transition_limits.py.  All nodes are deterministic.
"""
import os
for key in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[key]="1"
from math import factorial
import mpmath as mp
import numpy as np
from scipy.optimize import brentq,minimize_scalar
from scipy.special import roots_laguerre,roots_legendre
from transition_limits import original,check

def horizontal(n,k,B):
    # alpha is the small, positive horizontal exponent.
    a=B/(1.-B)
    p=1-a
    r=n/k
    def remainder(x, logarithm):
        small=np.abs(x)<.05
        y=np.where(small,x,0.)
        t=0.
        for j in range(19,1,-1):
            t=((-1)**(j+1)/j if logarithm else 1/factorial(j)) + y*t
        return np.where(small, y*y*t,
                        (np.log1p(x) if logarithm else np.expm1(x))-x)
    def value(z,kind=False):
        # z=L-(n/2)log(1+k/n); return Bcal * exp(-L)*Z(L) minus one
        h=-r*np.expm1(-2*z/n)
        pos=(h>-1.)
        h=np.where(pos,h,0.)
        # Remove both linear terms algebraically before subtraction.
        ln=(k/2)*remainder(h,True)-(n/2)*remainder(-2*z/n,False)
        if kind:  # the original density, not the cumulative volume
            ln+=-2*z/n-np.log1p(h)
        return np.expm1(np.where(pos,ln,-np.inf))
    u,w=roots_laguerre(92)
    def equation(t):
        return float(value(t/a)-w@value((t-u)/a))
    root=brentq(equation,0.,2.,xtol=3.e-12)
    ratio=float(value(root/a))
    # Independent signed integral of the exact profile against the
    # Beta density. The second term uses the much smaller unit scale.
    nodes,weights=roots_legendre(186)
    u2=22*(nodes+1)
    w2=22*weights*np.exp(-u2)
    def direct(t):
        left=value((t-u2)/a,True)
        right=value(t/a-u2,True)
        return float(w2@(left-a*right))/p
    sol=minimize_scalar(lambda t:-direct(t),bounds=(-.1,2.1),method='bounded',
                        options={'xatol':5.e-8})
    check(sol.success and 0.<root<2.,"peak failure")
    check(abs(sol.x-root)<2.e-4,"peak mismatch")
    check(abs(sol.fun+ratio)<2.e-9,"signed integral mismatch")
    return p/a*np.log1p(ratio),root,abs(sol.fun+ratio)

def normal(j,u,grid):
    n=j**4
    b=mp.mpf(u)/j
    L,loi,N=original(n,b,grid)
    B=-mp.expm1(-2*L/n)
    ratio=n*mp.log(b/B)/2+loi+mp.log(1-2*B)-(1-B)/B*mp.log(
          mp.sqrt(1-B)/(2*mp.sqrt(2*mp.pi*n)*B**mp.mpf('1.5')))
    return float(B),float(ratio)

def main():
    mp.mp.dps=65
    print("u v j nB4 nuB3 alpha_shift log_normal log_horizontal combined theory")
    max_n=max_h=0.
    tracks=0
    count=0
    for u in (.75,1.,1.25):
        a0=-1/(4*u**4)
        for j in [16,32,64,128,256,512,1024,2048,4096]:
            base,ln0=normal(j,u,0)
            B,ln=normal(j,u,1)
            max_n=max(max_n,abs(ln-ln0))
            n=j**4
            for v in (.5,1.,2.,None):
                k=int(v*j**3) if v is not None else n
                a1=-1/(u**3*v) if v is not None else 0.
                lh,peak,err=horizontal(n,k,B)
                max_h=max(max_h,err)
                scale=B**3*(n*k/(n+k))
                tag=str(v) if v is not None else "eq"
                print("%5.2f %4s %4d %10.6f %11.5f %.7f % .8f % .8f % .8f % .8f"%(
                     u,tag,j,n*B**4,scale,peak,ln,lh,ln+lh,a0+a1))
                count+=1
                if j==4096:
                    check(abs(ln-a0)<.002,"normal limit")
                    check(abs(lh-a1)<.025*(1+abs(a1)),"horizontal limit")
                    check(abs(peak-1)<.02,"stationarity scale")
                    if v is not None:
                        check(abs(ln+lh-a0)>.15 and abs(ln+lh-a1)>.08,
                              "omitting either correction escaped")
                    tracks+=1
    print("matched",count,"pairs on",tracks,"tracks")
    print("grid error normal %.3e, profile vs cumulative %.3e"%(max_n,max_h))
    check(max_n<.0002,"normal quadrature")
    print("PASS combined crossover, two horizontal routes, omissions rejected")

if __name__=="__main__":
    main()
