"""Original ball eigenfunction, primitive and derivative response.

No asymptotic curvature constant enters this module. Units are those of
RightEdge: observing radius 2, inward depth x=(R-r)*sqrt(n)/2.
"""
import os
for name in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[name]="1"
from math import sqrt,ceil,exp,log,log1p,expm1
import mpmath as mp
import numpy as np
from numpy.polynomial import Chebyshev
from scipy.linalg import eig_banded
from scipy.special import roots_legendre,roots_laguerre
from gaussian_renewal import check

def gauss(lo,hi,count):
    x,w=roots_legendre(count)
    return (hi-lo)/2*x+(lo+hi)/2,(hi-lo)/2*w

class Ball:
    def __init__(self,n,b,grid=0):
        self.n=n
        self.b=b
        a=sqrt(n*b)
        gamma=(n-1)/2
        N=n/(2*a)
        h=a*b
        degree=10+3*grid
        pieces=ceil((10+2*grid)*max(1.,h**(-1/3))/3.)
        length=3.*pieces
        check(length<N and 0<b<.1 and n>=512,"ball sampling range")
        z,w=gauss(0.,3.,degree)
        x=(3*np.arange(pieces)[:,None]+z).ravel()
        rw=np.sqrt(np.tile(w,pieces))
        self.count=count=len(x)
        band=min(count-1,(5+grid)*degree)
        i,j=np.where(np.arange(band+1)[:,None]+np.arange(count)<count)
        rows=i+j

        def kernel(s,t):
            d=(s+t)*(a/n)
            q=(s-t)**2/n
            geom=(1.-d)**2
            on=(d<1.-sqrt(b))&(q<1.)
            cut=np.where(on,geom,1.)
            frac=np.where(on,q,0.)
            loss=b*d*(2-d)/((1-b)*cut)
            lp=np.log1p(-np.where(on,loss,0.))
            ln=gamma*(lp+np.log1p(-frac)-np.log1p(-b*frac/cut))
            return np.exp(np.where(on,ln,-np.inf))

        entries=rw[rows]*rw[j]*kernel(x[rows],x[j])
        mat=np.zeros((band+1,count))
        mat[i,j]=entries
        lam,eig=eig_banded(mat,lower=True,select='i',select_range=(count-1,count-1),
                           check_finite=True)
        lam=float(lam[0])
        top=eig[:,0]
        if top.sum()<0:
            top=-top
        prod=np.bincount(rows,entries*top[j],minlength=count)
        prod+=np.bincount(j,entries*top[rows]*(i>0),minlength=count)
        check(top.min()>-5.e-9 and np.linalg.norm(prod-lam*top)<1.e-9,
              "finite Perron vector")
        self.lam=lam
        ref=rw*top
        def extend(s):
            return kernel(s[:,None],x[None,:])@ref/lam

        # The primitive norm has a cusp on the diagonal. Integrate one
        # triangle, with inner logarithmic radius u going from 0 to infinity.
        # Interpolate U on each panel by its Legendre cardinal functions.
        bary=np.array([1/np.prod(z[t]-np.delete(z,t)) for t in range(degree)])
        values=(top/rw).reshape(pieces,degree)
        def U(s):
            idx=np.minimum(np.floor(s/3.).astype(int),pieces-1)
            dist=(s-3.*idx)[...,None]-z
            weights=bary/np.where(dist==0.,1.e-100,dist)
            out=np.sum(weights*values[idx],axis=-1)/np.sum(weights,axis=-1)
            return np.where(s<length,out,0.)
        su,wu=gauss(0.,44+4*grid,100+30*grid)
        depth=-np.expm1(-2*su/n)
        inner=extend(N*depth)
        I=float(wu@(np.exp(-(1+3/n)*su)*inner))/a
        O=float(wu@(np.exp(-(1-3/n)*su)*extend(-N*np.expm1(2*su/n))))/a
        check(np.max(abs(inner-U(N*depth)))<1.e-4,"interpolation precision")
        norm=0.
        for s,t in zip(depth,wu*np.exp(-(1+3/n)*su)):
            xx=x+(N-x)*s
            norm+=t*((ref*(1-x/N)**2)@U(xx))
        norm*=2/a
        self.beta=I*O/norm
        self.IO=I*O

        # Derive lambda and c from the top eigenvalue and boundary terms.
        with mp.workdps(55):
            logT=mp.mpf(n-1)/2*mp.log1p(-mp.mpf(b))+mp.log(
                 mp.mpf(lam)/(mp.sqrt(n)*mp.beta(mp.mpf('.5'),mp.mpf(n+1)/2)))
            logc=logT+mp.mpf(n)/2*mp.log(4*mp.mpf(b))+mp.log(O/I)
            self.logcost=float(logc-mp.log1p(-mp.exp(logc)))
            self.B=float(-mp.expm1(2*(logT-mp.log1p(-mp.exp(logc)))/n))

        # J(v)/J(0), computed directly from the two-ball intersection derivative.
        on=entries>1.e-130
        i0,j0=rows[on],j[on]
        d=(x[i0]+x[j0])*(a/n)
        q=(x[i0]-x[j0])**2/n
        C0=entries[on]*top[i0]*top[j0]*np.where(i0==j0,1.,2.)/lam
        c1=b/((1-d)**2-b)
        c2=q/(1.-q)
        def ratio(v):
            delta1=-expm1(-2*v/n)*c1
            delta2=-expm1(2*v/n)*c2
            return C0@np.exp(gamma*(np.log1p(delta1)+np.log1p(delta2)))
        radius=13*sqrt(n)
        slope=b/(1-b)
        def reduced(v):
            return ratio(v)*exp(-slope*v)
        check(abs(reduced(0.)-1)<1.e-10,"derivative anchor")
        approx=Chebyshev.interpolate(lambda v:np.array([reduced(t) for t in v]),
                          22+6*grid,domain=(-radius,radius+64.))
        tests=np.linspace(-radius,radius+60.,15)+.1234
        self.response_error=max(abs(reduced(v)-approx(v)) for v in tests)
        check(self.response_error<5.e-7,"response Chebyshev check")
        ug,wg=roots_laguerre(18+4*grid)
        wg=wg*np.exp((slope-1/n)*ug)
        upper=ug<=62.
        ug,wg=ug[upper],wg[upper]
        den=wg@approx(ug)
        self.identity_error=abs(2*a/n*den/(I*O)-1)
        check(self.identity_error<2.e-7,"normalization from gradient integral")
        self.vmax=radius
        def reduced_response(v):
            return (approx(np.asarray(v)[...,None]+ug)@wg)/den
        response=Chebyshev.interpolate(reduced_response,22+6*grid,
                                       domain=(-radius,radius))
        def response_at(v):
            return np.exp((slope-1/n)*v)*response(v)
        self.W=response_at
        ti,wi=gauss(0.,1.,18+4*grid)
        def primitive(v):
            v=np.asarray(v)
            check(np.max(abs(v))<radius,"primitive extrapolation")
            return v*(response_at(v[...,None]*ti)@wi)
        self.primitive=primitive

def main():
    print("n b nodes B beta0 I*O_relerror J_interpolation max_grid_error")
    for n,b in ((2048,2/2048),(4096,.75/64),(32768,6/32768),
                (65536,65536**(-2/3)),(262144,1.25/512)):
        a=Ball(n,b,0)
        r=Ball(n,b,1)
        y=np.linspace(-2,2,51)*sqrt(n)
        error=max(abs(a.B/r.B-1),abs(a.beta/r.beta-1),
                  np.max(abs(a.primitive(y)-r.primitive(y)))/sqrt(n))
        print("%d %.9g %d %.9g %.9g %.4g %.4g %.4g"%(
              n,b,r.count,r.B,r.beta,r.identity_error,r.response_error,error))
        check(error<2.e-6,"two grids")
    print("PASS original radial response and independent normalization")

if __name__=="__main__":
    main()
