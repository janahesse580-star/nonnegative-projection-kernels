"""Mass-constrained section test with the finite radial and horizontal kernels.

The true dilation and the cutoff below are set before the final integration.
The derivative of the trial profile is NOT fitted to a limit curve.
"""
from math import log,exp,log1p,sqrt,expm1
from scipy.special import betainc
from horizontal_trials import Ball, Horizontal, curvature, check

def measure(ball,H,x):
    B=ball.B
    n,k=H.n,H.k
    p=1-H.alpha
    inv=expm1(2*H.z/n)
    W=1+(H.nu/n)/inv
    scale=sqrt(W)
    d=x*scale
    # Additional logarithmic loss predicted by the imposed mass.
    eta=d-W*log1p(x/scale)
    corr=H.nu/n*curvature(B*H.sigma)
    z=H.z+eta/p-d
    a=(B-log1p(-B)+corr)/p-H.lm/H.alpha
    h=a+d-log(ball.beta/B)
    X,v=H.nodes(-9.5,z/H.sigma)
    check(max(abs(X+h))<ball.vmax,"response interval")
    tail=betainc(n/2+1,k/2,n/(n+k)*exp(-2*z/n))
    check(abs(sum(v)+tail-1)<1.e-8,"cdf vs direct integral")
    m=1-tail+v@ball.primitive(X+h)-tail/ball.beta
    check(m>0,"positive trial numerator")
    r=exp(ball.logcost-log(ball.beta))
    shift=(z-H.z)+(H.logH(z)-H.logH(H.z))
    actual=(h+shift+H.lm/H.alpha-corr
            +log1p(-r*exp(-h-H.qlog-shift))-log(m-r))
    return W,eta,actual,actual-eta

def main():
    print("path n k/n x W predicted_log measured_log error grid")
    count=0
    for mode in ("bulk","tilt"):
        for n in (2**17,2**24):
            b=2/n if mode=="bulk" else .75/sqrt(n)
            balls=[Ball(n,b,g) for g in (0,1)]
            for ratio in (.25,1.,4.):
                k=int(n*ratio)
                hs=[Horizontal(n,k,ball.B,g) for g,ball in enumerate(balls)]
                for x in (-1.25,-.5,0.,.5,1.25):
                    one,two=[measure(ball,H,x) for ball,H in zip(balls,hs)]
                    W,eta,actual,error=two
                    grid=abs(one[2]-actual)
                    print("%4s %9d %4.2f %5.2f %10.5g %.8g %.8g % .4e %.3e"%(
                          mode,n,ratio,x,W,eta,actual,error,grid))
                    count+=1
                    check(grid<.0002,"grid sensitivity")
                    if n==2**24:
                        check(abs(error)<.055,"large-dimension profile")
                        if abs(x)>1:
                            check(min(abs(actual),abs(2*eta-actual),abs(-eta-actual))>.35,
                                  "flat, doubled, or reversed log loss")
    print("PASS",count,"fixed-mass finite-section tests with two grids")

if __name__=="__main__":
    main()
