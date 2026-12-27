"""Independent finite-ball lower trials for the moving right endpoint.

At the exact scalar cutoff, optimize only the physical size of a common
true section. The Gaussian prediction is evaluated AFTER this optimization.
These are deterministic numerical checks, not interval bounds or an
optimization over arbitrary measurable fields.
"""
from radial_trials import Ball,gauss,check,mp,np
from math import sqrt,log,exp,pi,log1p
from scipy.special import betainc,betaincc,log_ndtr
from scipy.optimize import brentq

def curvature(l):
    def logD(z):
        return l*l/4-l*z+log_ndtr(sqrt(2)*(z-l/2))
    b=brentq(lambda z:-z*z-.5*log(pi)-log(l)-logD(z),0.,11.,xtol=2.e-14)
    g=-logD(b)/l
    C=(g-b)**2+.5*(1-l*b)
    x,w=gauss(-10.,b,100)
    p=w*np.exp(l*(x+g-b)-x*x)/sqrt(pi)
    check(abs(p.sum()-1)<1.e-10 and abs(p@x)<1.e-10,"truncated tilt")
    check(abs(p@((x+g-b)**2)-C)<1.e-10,"curvature identity")
    return C

class Horizontal:
    def __init__(self,n,k,B,grid):
        self.n=n
        self.k=k
        self.nu=n*k/(n+k)
        self.sigma=sigma=sqrt(self.nu)
        self.alpha=alpha=B/(1-B)
        self.count=96+36*grid
        with mp.workdps(60):
            r=mp.mpf(k)/n
            self.logH0=float(mp.loggamma(1+(n+k)//2)-mp.loggamma(1+n//2)
                     -mp.loggamma(1+k//2)-mp.mpf(n)/2*mp.log1p(r)
                     -mp.mpf(k)/2*mp.log1p(1/r))
            check(n%2==0 and k%2==0,"integer grid")
            c=mp.mpf(n)/2*alpha
            self.mgf=float(mp.loggamma(1+n//2-c)-mp.loggamma(1+n//2)
                    +mp.loggamma(1+(n+k)//2)-mp.loggamma(1+(n+k)//2-c)
                    -c*mp.log1p(r))
        check(n/2*log1p(k/n)>10*sigma,"left tail underflow range")
        def residual(q):
            z=sigma*q
            x,p=self.nodes(-9.5,q)
            m=p@np.exp(alpha*(x-z))
            return self.logH(z)-log(alpha*m)
        self.z=z=sigma*brentq(residual,0.,8.,xtol=2.e-14)
        x,v=self.nodes(-9.5,z/sigma)
        self.x,self.v=x,v
        self.qlog=qlog=z+self.logH(z)
        r=n/(n+k)*exp(-2*z/n)
        tail=betainc(n/2+1,k/2,r)
        self.tail=tail
        # independent truncated moment at the same point from a tilted beta CDF
        other=self.mgf+log(betaincc(n/2+1-alpha*n/2,k/2,r))
        x2,w2=self.nodes(z/sigma,10.)
        self.lm=lm=log1p(v@np.expm1(alpha*x)-w2.sum())
        self.scalar=qlog-lm/alpha
        self.cross=max(abs(lm-other),abs(tail-w2.sum()),abs(v.sum()-1+tail))
        check(self.cross<2.e-8,"beta vs quadrature")
        dlog=lm-alpha*z
        check(abs(dlog-(self.logH(z)-log(alpha)))<1.e-9,"peak identity")
        check(abs(self.scalar-(log(alpha)-(1-alpha)/alpha*dlog))<2.e-7,
              "pressure identity")
    def logH(self,x):
        return self.logH0-x+(self.k/2)*np.log1p(
                         -(self.n/self.k)*np.expm1(-2*x/self.n))
    def nodes(self,a,b):
        z,w=gauss(a,b,self.count)
        x=z*self.sigma
        q=1/(1+(1+self.n/self.k)*np.expm1(2*x/self.n))
        return x,w*self.sigma*q*np.exp(self.logH(x))

def trial(ball,k,grid):
    H=Horizontal(ball.n,k,ball.B,grid)
    x,v=H.x,H.v
    h0=-H.lm/H.alpha
    logr=ball.logcost-log(ball.beta)
    r=exp(logr)
    def m(h):
        return 1-H.tail+v@ball.primitive(x+h)-H.tail/ball.beta
    def stationary(h):
        return (1-exp(logr-h-H.qlog))*(v@ball.W(x+h))-(m(h)-r)
    h=brentq(stationary,h0-3,h0+3,xtol=1.e-12)
    def added(u):
        return u-h0+log1p(-exp(logr-u-H.qlog))-log(m(u)-r)
    delta=added(h)
    check(added(h-.1)>delta and added(h+.1)>delta,"scale maximum")
    l=ball.B*H.sigma
    return np.array([l,H.z/H.sigma,H.scalar,delta,H.nu/ball.n*curvature(l),
                     H.cross,h-h0])

def main():
    print("b rule n k/n Bsqrt(nu) peak/sigma scalar_pressure "
          "trial_extra prediction delta beta_error grid_error")
    for rule,n in (("weak",4096),("weak",65536),("mid",4096),
                   ("mid",262144),("crit",4096),("crit",262144)):
        b={"weak":2/n,"mid":n**(-2/3),"crit":.75/sqrt(n)}[rule]
        first=Ball(n,b,0)
        second=Ball(n,b,1)
        for ratio in (.25,1.,4.):
            k=int(ratio*n)
            a=trial(first,k,0)
            c=trial(second,k,1)
            grid=abs(a[3]-c[3])
            l,z,scalar,extra,pred,cross,_=c
            print("%5s %8d %4.2f %.7f %.6f %11.5f % .7f % .7f % .7f %.2e %.2e"%(
                  rule,n,ratio,l,z,scalar,extra,pred,extra-pred,cross,grid))
            check(grid<2.e-5,"grid disagreement")
    print("PASS original trial sections with optimized physical scale")

if __name__=="__main__":
    main()
