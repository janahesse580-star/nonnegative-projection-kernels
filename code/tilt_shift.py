"""Separate integral and spectral tests for the two small-tilt terms.

The averaged square difference uses one integrable subtraction.
Computing the change in the eigenvalue through a localized residual
avoids the loss of six orders from subtracting the eigenvalue at one.
All checks are floating point diagnostics.
"""
import os
for key in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[key]="1"
from math import sqrt,pi,exp,log,log1p,expm1
import numpy as np
from scipy.linalg import solve,eigh
from scipy.special import airy,ndtr,zeta,ai_zeros,roots_legendre
from gaussian_renewal import C,beta,gauss,phi,check

a1=ai_zeros(1)[0][0]
c=4**(1/3)
kappa=-zeta(-.5)/(3*sqrt(2*pi))

def f(x):
    return 2*airy(c*x+a1)[0]/(c*airy(a1)[1])

def subtracted(L,N):
    # Solve the compactly truncated equation for e itself, not for
    # the affine continuation used in gaussian_renewal.py.
    x,w=gauss(L,N)
    z=x+beta
    rhs=lambda y:phi(y)-(y+beta)*ndtr(-y)
    G=phi(x[:,None]-x[None,:])*w
    e=solve(np.eye(N)-G,rhs(x))
    def val(y):
        return rhs(y)+phi(y[...,None]-x)@(e*w)
    u=e+z
    A=phi(x[:,None]+x[None,:])*w
    cubic=A@((beta-x)**3)
    quart=A@((beta-x)**4)
    L3=e+cubic/3
    L4= -quart/3+A@((beta-x)**2)-z*e-G@(z*e)
    D0=w@e-beta**2/2
    D1=beta**3/3-w@(z*e)
    D2=(w@(z*z*e)-beta**4/4)/2
    square=w@((2*z+e)*e)-beta**3/3
    j=w@(z*e**2)+beta**4/4
    t5=4*C*(w@(u*L3))
    t6=4*(w@(u*L4))-1/6
    ans=np.array([float(val(np.array(0.))),D0,D1,D2,square,j,t5,t6])
    return ans,(x,w,e,val)

def direct(q,layer,res):
    x,w,e,ev=layer
    q2=q*q
    h=q2*q
    L=(9. if res==0 else 10.)/q
    N=int(np.ceil((2.75 if res==0 else 3.05)*L))+42
    y,v=gauss(L,N)
    sw=np.sqrt(v)
    u=sw*np.exp(-h*y)
    M=phi(y[:,None]-y[None,:])*u[:,None]*u[None,:]
    g,V=eigh(M,subset_by_index=[N-1,N-1],driver='evr')
    p=V[:,0]
    if p.sum()<0: p=-p
    t=g[0]
    gsmall=phi(x[:,None]-y[None,:])*np.exp(-h*(x[:,None]+y[None,:]))
    boundary=gsmall@(p*sw)/t
    p0=(phi(y)*u)@p/t
    # R/(2 sqrt(q)), with the linear parts subtracted analytically.
    star=-C*q2+2*beta*h-h*h/6
    ab=x[:,None]-x[None,:]
    plus=x[:,None]+x[None,:]
    pol=q*(beta-x)
    R=-(phi(plus)*(np.exp(-h*ab)*(f(pol)/2.)-pol))@w
    R+=q*((phi(ab)*np.expm1(-h*plus))@(w*e)-expm1(star)*e)
    overlap=sqrt(q)*((p*sw)@f(q*(y+beta))+2*q*((w*boundary)@e))
    shift=2*sqrt(q)*((w*boundary)@R)/overlap
    d=log1p(shift*exp(-star))-h*h/6
    raw=log(t)+C*q2-2*beta*h
    check(abs(raw-d)<3.e-10,"localized vs direct shift")
    check(abs(p0/sqrt(2*h)-1)<3.e-7,"endpoint normalization")
    check(abs(overlap-1)<.001,"overlap loss")
    return d/q**5,(d-2*C*kappa*q**5)/q**6,raw-d,N

def main():
    print("L N e(0) D0 D1 D2 finite_square moment c5 c6")
    for L,N in [(8.,64),(12.,84),(16.,120)]:
        vals,layer=subtracted(L,N)
        print("%2d %3d "%(L,N)+" ".join("%.11f"%a for a in vals))
    expected=np.array([1/sqrt(2)-beta,-.125,kappa,1/384,kappa/2])
    check(max(abs(vals[:5]-expected))<2.e-8,"boundary moments")
    c5,c6=2*C*kappa,1/12-8*vals[5]
    print("predicted c5 c6: %.11f %.11f"%(c5,c6))
    check(max(abs(vals[6]-c5),abs(vals[7]-c6))<2.e-7,"integral reduction")
    print("q c5_before_c6 c6_separated discrepancy n0 n1")
    series=[]
    for q in [.16,.12,.09,.07,.05,.035,.025,.018]:
        a,b,err0,n0=direct(q,layer,0)
        d,v,err1,n1=direct(q,layer,1)
        series.append((q,v))
        print("%.4f %.9f % .9f %.3e %4d %4d"%(q,d,v,max(abs(err0),abs(err1)),n0,n1))
        check(max(abs(d-a),abs(v-b))<2.e-5,"two-grid diagnostics")
    x,y=np.array(series[-5:]).T
    est=np.polynomial.polynomial.polyfit(x,y,2)[0]
    print("fitted c6 at zero %.8f"%est)
    check(abs(v-c6)<.02 and abs(est-c6)<.001,"last coefficient")
    check(abs(d-c5)<.009 and abs(d)>.1 and est<-.1,"zero or reversed coefficients not detected")
    check(abs(c6-(1/12-8*(vals[5]-beta**4/4)))>.20,"missing untranslated interval not detected")
    print("PASS moments, localized residuals, sign and translation tests")
if __name__=="__main__":
    main()
