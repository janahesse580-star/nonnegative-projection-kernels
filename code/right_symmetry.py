"""Check the moving radius identity without substituting its asymptotic kernel.

All Gaussian quadrature in this file is floating point. It tests the
identities and possible swapped factors, and is not used for a theorem.
"""
import os
for name in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[name]="1"
from math import sqrt, log, exp
import numpy as np
from scipy.special import roots_legendre
from scipy.linalg import svd

def check(ok, why):
    if not ok:
        raise ArithmeticError(why)

def quad(n,l,h):
    x,w=roots_legendre(n)
    return l+(h-l)*(x+1)/2,w*(h-l)/2

def experiment(n,B,d,order):
    # Physical radii r=B-l*x, s=B-l*y. The first support extends to x=-d.
    alpha=(n-1)/2
    h=sqrt(n)/B**3
    a=sqrt(n)/B
    l=2/sqrt(n)*min(1.,1/h)
    A=B+l*d
    check(A-B<2 and B>2,"bad geometric input")
    low=-d
    high=min(B/l,18*max(1.,h**(-1/3)))
    N=int(np.ceil(order*max(1.,high/20.)))
    u,wu=quad(N,low,high)
    v,wv=quad(N,0.,high)
    def logkernel(x,y):
        # Exact factorization with a common constant removed.
        q=l*(x-y)/2
        t=-l*(x+y)/2
        p=B+t
        mask=(np.abs(q)<1)&(p>1)
        P=np.where(mask,p,2.)
        Q=np.where(mask,q,0.)
        t=np.where(mask,t,0.)
        f=np.log1p(t*(2*B+t)/(P**2*(B*B-1)))+np.log1p(-Q*Q)-np.log1p(-(Q/P)**2)
        return np.where(mask,alpha*f,-np.inf)
    raw=logkernel(u[:,None],v[None,:])
    peak=raw.max()
    matrix=wu[:,None]**.5*np.exp(raw-peak)*wv[None,:]**.5
    U,s,Vh=svd(matrix,full_matrices=False,lapack_driver="gesvd")
    U,V=U[:,0],Vh[0,:]
    if U.sum()<0: U,V=-U,-V
    check(min(U.min(),V.min())>-1.e-11,"orientation")
    sigma=s[0]
    check(np.linalg.norm(matrix@V-sigma*U)<1.e-11*sigma,"left residual")
    check(np.linalg.norm(matrix.T@U-sigma*V)<1.e-11*sigma,"right residual")
    def profile(x,y,W):
        return np.exp(logkernel(np.asarray(x)[...,None],y)-peak)@W/sigma
    left=lambda x:profile(x,v,V*np.sqrt(wv))
    right=lambda x:profile(x,u,U*np.sqrt(wu))
    # Direct normalized squared L2 of a primitive. Split the triangle at
    # r=s, s=r exp(-z/(alpha+2)). Independent of any boundary equation.
    z,w=quad(order,0.,42.)
    w=w*np.exp(-z)
    def integral(x,weights,F,R,x0):
        r=B-l*x
        val=0.
        for k in range(0,len(z),8):
            t=z[k:k+8]
            q=x[:,None]-r[:,None]*np.expm1(-t[None,:]/(alpha+2))/l
            val+=np.dot(weights*r*r,F(q)@w[k:k+8])
        sq=2*val/(alpha+2)
        # Independent mass and exterior integrals, extrapolating the
        # derivative by the untruncated ball convolution outside support.
        I=(R/l)/(alpha+2)*np.dot(w,F(x0-(R/l)*np.expm1(-z/(alpha+2))))
        O=(R/l)/(alpha-1)*np.dot(w,F(x0-(R/l)*np.expm1(z/(alpha-1))))
        return sq,I,O
    U2,IU,OU=integral(u,U*np.sqrt(wu),left,A,-d)
    V2,IV,OV=integral(v,V*np.sqrt(wv),right,B,0.)
    beta=alpha*l/B
    direct=beta**2*(U2-V2)/(l*B)
    edges=beta**2*(IV*OV-(A/B)*IU*OU)
    wrong=beta**2*(IV*OV-IU*OU)
    # Boundary identities normalized per coordinate used in the paper.
    slope=edges/d if h<=1 else edges/(d/h**2)
    return np.array([h,d,direct,edges,wrong,slope,left(-d),right(0.),sigma])

def main():
    print("     n    B    h       d       direct        edge          missing A/B    slope     U(0)    V(0)")
    rows=[]
    for B,a,Ds in [(6,1,[.08,.8]),(8,2,[.02,.4,1.2]),(8,8,[.1,1]),
                   (8,32,[.005,.4,2.]),(12,144,[.015,.3,1.5]),
                   (20,1200,[.001,.45,.97,1.,1.3]),(30,10800,[.0001,.3,.9,1.,1.1,1.35])]:
        n=(B*a)**2
        h=a/B**2
        for D in Ds:
            d=D*max(1.,h**2)
            t=experiment(n,B,d,48)
            r=experiment(n,B,d,66)
            print(f"{n:9d} {B:3d} {h:7.4f} {d:8.4f} {r[2]:13.8f} {r[3]:13.8f} {r[4]:13.8f} {r[5]:10.5f} {r[6]:7.4f} {r[7]:7.4f}",flush=True)
            check(abs(r[2]-r[3])<4.e-6,"mass identity")
            check(np.max(abs(r[2:5]-t[2:5]))<5.e-5,"quadrature change")
            check(0<r[2] and 0<r[3] and r[7]>r[6],"boundary order")
            rows.append(r)
    check(max(abs(r[2]-r[4]) for r in rows)>.0005,"missing radius factor")
    check(abs(rows[-6][5]-4)<.5,"small shift in the corner limit")
    check(rows[-1][6]<.02*rows[-1][7],"interior peak not resolved")
    print(len(rows),"actual-kernel tests passed. Missing radius factor rejected.")
if __name__=="__main__":
    main()
