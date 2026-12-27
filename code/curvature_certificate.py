"""An Arb certificate for the unique interior maximum of the curvature.

The two unbounded ranges z<=0 and z>=3 are proved in the paper.
Here each accepted leaf covers a whole real interval, endpoints included.
"""
from flint import arb, fmpq, ctx
from fractions import Fraction as Q
from functools import lru_cache
ctx.prec=192

def check(ok,msg):
    if not ok:
        raise ArithmeticError(msg)

def r(x):
    a=Q(x)
    return arb(fmpq(a.numerator,a.denominator))

@lru_cache(None)
def endpoints(z):
    a=r(z)
    A=(1+a.erf())/2
    ll=(-a*a).exp()/(arb.pi().sqrt()*A)
    return A,ll,a+ll/2

def values(left,right):
    A1,l1,b1=endpoints(left)
    A2,l2,b2=endpoints(right)
    # monotone endpoints for A, l and b, proved before the certificate
    A=A1.union(A2)
    ll=l1.union(l2)
    b=b1.union(b2)
    v=1-ll*b
    q=1/(2*b)-ll/2
    u=-A.log()/ll-ll/4
    F=4*u*(q-u)-ll*(b-q)
    up=2*b*(u-q)
    qp=ll*b-q/b
    G=4*((q-2*u)*up+u*qp)+2*ll*b*(b-q)-ll*(v-qp)
    return F,G,ll,u*u+v/2

def certify(left,right,mode,depth=0):
    F,G,_,_=values(left,right)
    good=F<0 if mode<0 else F>0 if mode>0 else G>0
    if good:
        return 1,depth
    check(depth<28,"unresolved interval")
    mid=(left+right)/2
    n1,d1=certify(left,mid,mode,depth+1)
    n2,d2=certify(mid,right,mode,depth+1)
    return n1+n2,max(d1,d2)

def main():
    for lo,hi,mode in [(Q(0),Q(127,64),-1),(Q(127,64),Q(2),0),(Q(2),Q(3),1)]:
        leaves,depth=certify(lo,hi,mode)
        tag={-1:"F < 0",0:"F' > 0",1:"F > 0"}[mode]
        print(lo,hi,tag,"leaves",leaves,"max_depth",depth)
    left=Q('1.99349599757176925657596787449')
    right=left+Q(1,10**29)
    check(values(left,left)[0]<0 and values(right,right)[0]>0,"root bracket")
    _,_,ll,C=values(left,right)
    def between(x,a,b):
        return r(Q(a))<x and x<r(Q(b))
    check(between(ll,".01063099618631629487216963",".01063099618631629487216964"),
          "tilt bounds")
    check(between(C,".53956232851052091025213391",".53956232851052091025213392"),
          "curvature bounds")
    print("z in",r(left).union(r(right)).str(35))
    print("tilt",ll.str(35))
    print("maximum",C.str(35))
    check(not (C<=r('.5')) and C>r('.5395623285'),"missing overshoot")
    check(values(Q(2),Q(2))[0]>0 and values(Q('1.99'),Q('1.99'))[0]<0,
          "incorrect root or sign")
    print("PASS continuous interval certificate and wrong cap rejected")

if __name__=="__main__":
    main()
