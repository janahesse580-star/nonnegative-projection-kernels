"""Half-line checks by transfer matrices, with and without linear weight.

Z and u' are obtained separately. The comparison uses independent shifted
singular problems. Outputs are floating point diagnostics.
"""
import os
for s in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[s]="1"
import numpy as np
from scipy.special import roots_legendre,zeta
from scipy.linalg import eigh,solve,svd
from math import sqrt,pi,exp

def check(ok,why):
    if not ok: raise ArithmeticError(why)

def quad(L,n):
    x,w=roots_legendre(n)
    return L*(x+1)/2,np.sqrt(w*L/2)

phi0=1/sqrt(2*pi)
def zero(L):
    x,w=quad(L,3*L+20)
    k=phi0*np.exp(-.5*(x[:,None]-x[None,:])**2)*w[:,None]*w[None,:]
    g=phi0*w*np.exp(-.5*x*x)
    a=phi0+np.dot(g,solve(np.eye(len(x))-k,g,assume_a='pos'))
    b=phi0-np.dot(g,solve(np.eye(len(x))+k,g,assume_a='pos'))
    return a,b

def positive(H,N):
    x,w=quad(16*max(1,H**(-1/3))/max(1,H),N)
    def kern(d):
        return phi0*np.exp(-H*(x[:,None]+x[None,:])-.5*(np.subtract.outer(x,x)-d)**2)*w[:,None]*w[None,:]
    k=kern(0)
    t,u=eigh(k,subset_by_index=[N-1,N-1])
    t=float(t[-1])
    g=phi0*w*np.exp(-H*x-.5*x*x)
    u=u[:,0]*t/np.dot(g,u[:,0])
    deriv=np.dot((x-H)*g,u)/t
    zd=(phi0-np.dot(g,solve(t*np.eye(N)+k,g,assume_a='pos')))/t
    check(abs(np.dot(u,u)*2*H-1)<1.e-8,"integration by parts")
    def shifted(d):
        l,s,r=svd(kern(d),full_matrices=False,lapack_driver="gesvd")
        left=np.dot(g*np.exp(-d*x-.5*d*d),r[0,:])/s[0]
        right=np.dot(g*np.exp(d*x-.5*d*d),l[:,0])/s[0]
        # Odd under exchange, so centered slope of the relative difference.
        return 2*(right-left)/(d*(right+left))
    step=.0008/max(1.,H)
    diff=(4*shifted(step/2)-shifted(step))/3
    check(abs(diff-(deriv+zd))<3.e-7,"displaced SVD")
    check(diff>0,"loss of strictness")
    return deriv,zd,diff

def main():
    c=zeta(1.5,1.)*phi0
    z=c*(1-1/sqrt(2))
    print("zero potential      exact derivative, Z(0), slope")
    print("target",f"{c:.11f} {z:.11f} {2*(c+z):.11f}")
    err=10.
    for L in (8,16,32,64,128):
        a,b=zero(L)
        check(abs(a-c)<err and abs(b-z)<2.e-8,"cycle comparison")
        err=abs(a-c)
        print(f"{L:5d}  {a:.11f} {b:.11f} {2*(a+b):.11f}")
    check(err<.009 and abs(2*a-2*(c+z))>.5,"omitted antisymmetric term")
    print("H         derivative         Z(0)     shift slope        sum")
    for h in [.001,.01,.1,.5,1.,2.,8.]:
        num=int(58*max(1,h**(-1/3)))
        x=positive(h,num)
        y=positive(h,num+22)
        check(max(abs(a-b) for a,b in zip(x,y))<2.e-7,"order")
        a,b,d=y
        if h==8.:
            check(a<0 and b>0,"wrong sign if Z omitted")
        print(f"{h:6g}  {a:14.10f} {b:12.10f} {d:12.10f} {a+b:12.10f}")
    print("5 half-line truncations and 7 positive slopes passed; omission rejected.")
if __name__=="__main__":
    main()
