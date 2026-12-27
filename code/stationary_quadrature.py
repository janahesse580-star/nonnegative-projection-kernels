"""Check the stationary point and its local pressure by positive quadrature.

The ratio k/n ranges from a single projected coordinate to k=n*n+1.
Uses the density of X plus an independent unit exponential. There is no
regularized incomplete beta function and no normal approximation here.
"""
from math import exp,expm1,log,log1p,sqrt
from scipy.optimize import brentq
from scipy.integrate import quad
import mpmath as mp
from gaussian_renewal import check

def integ(fun,a,b):
    if a>=b:
        return 0.
    y,err=quad(fun,a,b,epsabs=5.e-11,epsrel=4.e-11,limit=140)
    check(err<2.e-8*(1+abs(y)),"integration uncertainty")
    return y

def scalar(n,k,mode):
    nu=n*k/(n+k)
    sigma=sqrt(nu)
    y0=n/2*log1p(k/n)
    L={"small":log(nu),"fast":.25*n,"fixed":sqrt(n),
       "tilt":log(sigma/.7),"high":.25*log(n)}[mode]
    # log(B) is used directly for exp(-n/4), which may underflow.
    B=exp(-L)
    alpha=B/(1-B)
    logalpha=-L-log1p(-B)
    with mp.workdps(78):
        v,m=mp.mpf(n)/2,mp.mpf(k)/2
        h0=float(mp.loggamma(v+m+1)-mp.loggamma(v+1)-mp.loggamma(m+1)
               -v*mp.log1p(m/v)-m*mp.log1p(v/m))
    def lh(x):
        if x<=-y0:
            return -float("inf")
        return h0-x+(k/2)*log1p(-(n/k)*expm1(-2*x/n))
    def D(b):
        if alpha*sigma>3:
            return integ(lambda s:exp(lh(b-s/alpha)-s)/alpha,0.,50.)
        left=max(-y0/sigma,-14.)
        right=min(b/sigma,14.+65./sigma)
        f=lambda s:exp(lh(s*sigma)+alpha*(s*sigma-b))*sigma
        return integ(f,left,min(0.,right))+integ(f,max(left,0.),right)
    def station(b):
        return lh(b)-logalpha-log(D(b))
    hi=1.
    while station(hi)>0:
        hi*=2
    peak=brentq(station,0.,hi,xtol=3.e-11)
    # At exp(-n/4) the absolute size of the logarithms can exceed
    # 2**32. Refine the root with a local coordinate and an mp anchor.
    if mode=="fast":
        with mp.workdps(52):
            cent=mp.mpf(peak)
            coef=(v/m)*mp.expm1(-cent/v)
            base=float(h0-cent+m*mp.log1p(-coef)+L)
            ratio=float((v/m)*mp.exp(-cent/v)/(1-coef))
        f=lambda u:base-u+(k/2)*log1p(-ratio*expm1(-2*u/n))-log(D(peak+u))
        shift=brentq(f,-.01,.01,xtol=1.e-12)
        check(abs(f(shift))<2.e-7,"local stationarity")
        peak+=shift
    else:
        check(abs(station(peak))<2.e-7,"stationarity")
    W=1+nu/n/expm1(2*peak/n)
    check(W>=1,"positive width")
    z0=D(peak)
    ratio=(n/k)*exp(-2*peak/n)/(1-(n/k)*expm1(-2*peak/n))
    def lh_diff(u):
        if peak+u<=-y0:
            return -float("inf")
        return -u+(k/2)*log1p(-ratio*expm1(-2*u/n))
    errors=[]
    for r in (-1.,-.5,.5,1.):
        y=-r*sqrt(W)
        # D(peak)-D(peak+y) by the exact derivative identity
        # to avoid cancellation even if B itself is below binary64.
        if alpha*abs(y)<4:
            loss=y/(1-B)*integ(lambda x:-expm1(lh_diff(x*y))
                               *exp(-alpha*y*(1-x)),0.,1.)
        else:
            loss=(1-D(peak+y)/z0)/B
        target=W*(expm1(r/sqrt(W))-r/sqrt(W))
        errors.append(abs(loss-target))
        check(loss>0,"inverted sign at maximum")
        if mode in ("fixed","fast") and r==1:
            check(abs(loss-.5)>.08,"Gaussian substitution")
    shift=0.
    if mode=="small":
        t=brentq(lambda b:lh(b)+L,0.,hi,xtol=3.e-11)
        shift=peak-t
        check(.3<shift<.8,"missing or doubled half-shift")
    return W,shift,max(errors)

def main():
    print("path n k W peak_shift_if_small max_loss_error")
    count=0
    for j in (18,26,34):
        n=2**j
        for mode,k in [("fixed",1),("fixed",3),("fast",n+1),
                     ("small",n+1),("small",n*n+1),
                     ("tilt",n+1),("high",n+1)]:
            W,shift,error=scalar(n,k,mode)
            print("%5s %11d %22d %.7g %.7g %.4g"%(mode,n,k,W,shift,error))
            if j==34:
                check(error<.04,"critical-window convergence")
                if mode=="small":
                    check(abs(shift-.5)<.035,"constant mode displacement")
            count+=1
    print("PASS",count,"odd-rank and extreme-ratio quadratures")

if __name__=="__main__":
    main()
