"""Independent identities, enclosure checks and counterexample tests.

Deterministic. Run from anywhere. Floating checks diagnose errors only.
"""
from fractions import Fraction as Fraction
from math import exp, log, pi, sqrt, cos
import sys
import platform
import mpmath as mp
import numpy as np
import scipy
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import betainc, gammaln, roots_legendre

mp.mp.dps = 65
M = mp.mpf
mutants = []


def check(good, name):
    if not good:
        raise AssertionError(name)


def reject(name, would_pass):
    check(not would_pass, "undetected mutation " + name)
    mutants.append(name)


def young():
    # Compute the Beckner constants from conjugate exponents, without L.
    def coeff(exponent):
        conjugate = exponent/(exponent-1)
        return mp.sqrt(exponent**(1/exponent)/conjugate**(1/conjugate))
    worst = M(0)
    for i in range(1, 504):
        u = mp.sqrt(2)*i/504
        s = (4-2*u*u)/(4-u*u)
        def value(z):
            return coeff(2/(2-z))**2 * coeff(1/z) * u**z
        wanted = u*mp.sqrt(1-u*u/4)
        worst = max(worst, abs(value(s)/wanted-1))
        for z in (s/2, (1+s)/2):
            check(value(z)>wanted, "strict Young minimizer")
    check(worst < M('1e-56'), "Young constant")
    reject("omit a Beckner factor", abs(value(s)/coeff(2/(2-s))/wanted-1)<M('1e-20'))
    reject("replace U^2/4 by U^2/2", abs(value(s)-u*mp.sqrt(1-u*u/2))<M('1e-20'))
    print("Young: 503 exact-input high precision points; worst relative residual",mp.nstr(worst,5))


def radial():
    # x=S exp(-v). Integrate on the half-line, independent of the cap code.
    for b in map(M,['-0.4','-0.25','0','0.125','0.5','1','3.75']):
        S = 2*(b+1)/(2*b+1)
        def density(v):
            return v/2 if b==0 else (1+b)/(b*S)*(-mp.expm1(-b*v))
        def moment(j, h):
            return mp.quad(lambda v: S*mp.exp(-v)*density(v)**j*h(v), [0,2,mp.inf])
        for j in (1,2):
            check(abs(moment(j,lambda v:1)-1)<M('1e-52'), "radial normalization")
        H = lambda v: mp.log(S)-v if b==0 else S**b*mp.exp(-b*v)
        want = mp.log(2)-2 if b==0 else S**b/(1+2*b)
        check(abs(moment(1,H)-want)<M('1e-51'), "radial moment")
        # Deficit identity with competitor uniform on [0,1].
        prod=mp.quad(lambda v:S*mp.exp(-v)*density(v),[mp.log(S),mp.inf])
        loss=2-2*prod
        computed = want+loss if b==0 else want*(1+b*loss)
        true = -1 if b==0 else 1/(1+b)
        check(abs(computed-true)<M('1e-52'), "deficit identity")
    # Start from f(t)=a^2 exp(-a^2 t/2)/2; using X=a*t
    # instead of X=(||f||_2^2)*t leaves an incorrect squared norm.
    a=M(6)
    g=lambda x,scale:(a*a/2)/scale*mp.exp(-a*a*x/(2*scale))
    good=mp.quad(lambda x:g(x,a*a/4)**2,[0,mp.inf])
    bad=mp.quad(lambda x:g(x,a)**2,[0,mp.inf])
    check(abs(good-1)<M("1e-40"), "volume normalization")
    reject("lost squared scale in Jacobian", abs(bad-1)<M("1e-40"))
    print("Profiles: 7 signed powers, masses, squared norms and deficit identities PASS")


def geometry():
    # Exact 1D endpoint. For m odd, compare angular beta to a binomial polynomial.
    for n in (2,10,1000,100000):
        h=Fraction(1,n)
        tail=(h/(1+h))**2
        check((1-1/(1+h))/tail==n+1, "m=1 endpoint")
    for m in (3,5,11,31,61):
        n=(m-3)//2
        for x in (M('0.03125'),M('0.25'),M('0.6')):
            cap=sum((-1)**j*mp.binomial(n,j)*(1-x**(2*j+1))/(2*j+1) for j in range(n+1))
            cap /= mp.beta(M('0.5'),n+1)
            other=mp.betainc(n+1,M('0.5'),0,1-x*x,regularized=True)/2
            check(abs(cap-other)<M('1e-50'),"odd cap")
    reject("reverse near and far angular caps",abs(1-cap-other)<1e-9)
    rho,sigma=0.3,0.8
    geometric=(rho*rho+sigma*sigma-1)/(2*rho*sigma)
    reject("use AM-GM as an identity for unequal radii",
           abs(geometric-(1-1/(2*rho*sigma)))<1e-12)
    for m in (1,2,3,9,32):
        a=(m+1)/2
        for u in (.3,1.,1.35,1.7):
            integral=quad(lambda r:m*r**(m-1)*betainc(a,.5,1-r*r/4),0,u,epsabs=1e-13)[0]
            closed=u**m*betainc(a,.5,1-u*u/4)+betainc(a,a,u*u/4)
            check(abs(integral-closed)<4e-12, "ball overlap")
            if m==1:
                check(abs(closed-(u-u*u/4))<1e-13, "triangular law")
    reject("missing overlap boundary term", abs(integral-betainc(a,a,u*u/4))<1e-12)
    print("Geometry: m=1 endpoint, 15 odd-dimensional caps, 20 distance checks PASS")


def horizontal():
    # Normalize W via beta. Compare exact complex beta ratios with products.
    for k,m in ((1,1),(3,5),(12,4),(37,129),(513,32),(1024,1024),(51,100000)):
        a,c=M(m)/2,M(k)/2
        B=mp.gamma(1+a)*mp.gamma(1+c)/mp.gamma(1+a+c)*(1+c/a)**a*(1+a/c)**c
        z=a/(a+c)
        pdf=z**(a+1)*(1-z)**(c-1)/(a*mp.beta(a+1,c))
        check(abs(pdf*B-1)<M('1e-56'),"horizontal density at d0")
        j=(k-1)//2
        if j:
            for t in map(M,('0.01','0.5','10.125')):
                ratio=abs(mp.beta(a+1-1j*a*t,j)/mp.beta(a+1,j))
                product=mp.fprod(1/mp.sqrt(1+(a*t/(a+h))**2) for h in range(1,j+1))
                check(abs(ratio/product-1)<M('1e-54'), "complex gamma product")
                variance=mp.fsum((a/(a+h))**2 for h in range(1,j+1))
                check(ratio <= (1+t*t)**(-variance/2), "Fourier majorant")
        check(B>=1,"Stirling factor")
    reject("interchange B and 1/B", abs(pdf/B-1)<M('1e-45'))
    print("Horizontal: 7 (k,m) pairs including extreme aspect ratios PASS")
    print("m k | scaled lower and upper for D_(m,k)(s) (s=1), target 1")
    for m,k in ((32,32),(128,128),(512,512),(2048,2048),(512,128),(512,2048)):
        n=(k-1)//2
        s2=np.sum((m/(m+2*np.arange(1,n+1,dtype=float)))**2)
        d0=m*log(1+k/m)/2
        logB=(gammaln(1+k/2)+gammaln(1+m/2)-gammaln(1+(m+k)/2)
              +k*log(1+m/k)/2+d0)
        def integrand(t):
            z=1-m/k*np.expm1(-2*t/m)
            if z<=0: return 0
            return 2*exp(-2*t/m)*(1-exp(t))*z**(k/2-1)
        lower=quad(integrand,-min(d0,50),0,epsabs=1e-12)[0]
        upper=exp(logB+gammaln((s2-1)/2)-gammaln(s2/2))/(2*sqrt(pi))
        check(lower<=upper,"horizontal squeeze")
        print(f"{m:4} {k:4} | {lower:.10f} {upper:.10f}")


def periodic():
    # Average over phase BEFORE integrating w, move the endpoint by root
    # finding, and use the actual positive-part integrand. No differentiation
    # of a clipped integrand in this numerical test.
    integr=lambda L:quad(lambda t:exp(-2*L*(1-t*t)),0,1,epsabs=1e-14)[0]-1/3
    L=brentq(integr,.5,1.5,xtol=5e-15)
    R=sqrt(2*L)
    S=t=Fraction(1)
    for j in range(1,7):
        t*=-Fraction(4,2*j+1)
        S+=t
    check(S==Fraction(44123,135135) and 2*(Fraction(1,3)-S)>Fraction(18,512*3),
          "rational positive second variation")
    base=2*R*exp(-L)/(3*sqrt(2*pi))
    print(f"Periodic k=1 s=2: L={L:.14f}, best constant scale={base:.15f}")
    for n in (1,2,4,8,16):
        q=2*pi*n/R
        nodes,weights=roots_legendre(96)
        def integrate(eps):
            phases=np.arange(48)*2*pi/48
            total=0.
            for C in np.cos(phases):
                shifted=lambda w:L+2*eps*C*np.cos(q*w/2)
                edge=brentq(lambda w:shifted(w)-w*w/2,.9*R,1.1*R,xtol=4e-15)
                w=(nodes+1)*edge/2
                a=shifted(w)
                val=-.5*np.exp(-a)*np.expm1(w*w-2*a)
                total+=weights@val*edge/sqrt(2*pi)
            return total/len(phases)
        h=0.00025
        first=2*(integrate(h)-base)/h**2
        second=2*(integrate(h/2)-base)/(h/2)**2
        numerical=(4*second-first)/3
        predicted=exp(-L)/sqrt(2*pi)*(4/R-2*R+quad(
            lambda w:(1-9*exp(-2*L+w*w))*cos(q*w),0,R,epsabs=1e-12,limit=200)[0])
        check(abs(numerical-predicted)<5e-7, "moving endpoint")
        check((numerical>0)==(n>=4),"frequency sign")
        print(f"  n={n:2} direct={numerical: .10f}  predicted={predicted: .10f}  gain(h)={first*h*h/2: .3e}")
    reject("drop moving endpoints",abs(predicted-4/R*exp(-L)/sqrt(2*pi)-numerical)<5e-7)
    reject("constant scale extremizes",first<=0)


if __name__ == "__main__":
    print(sys.version.split()[0],platform.system(),mp.__version__,np.__version__,scipy.__version__)
    young()
    radial()
    geometry()
    horizontal()
    periodic()
    for mutant in mutants:
        print("REJECT",mutant)
    print("All checks passed.")
