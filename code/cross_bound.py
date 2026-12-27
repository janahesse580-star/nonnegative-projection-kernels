"""Outward integer certificate for the mixed interval constant.

This file uses only the Python standard library. Scale 10^100.
The arctangent enclosures are consecutive partial sums of an
alternating Taylor series with nonincreasing term magnitudes.
"""
from math import isqrt

Q=10**100


def check(a, why):
    if not a:
        raise ArithmeticError(why)


def updiv(a,b):
    return -((-a)//b)


class Box:
    def __init__(self,lo,hi=None):
        self.l=lo
        self.h=lo if hi is None else hi
        check(self.l<=self.h,"inverted box")

    def __add__(self,y):
        return Box(self.l+y.l,self.h+y.h)

    def __neg__(self):
        return Box(-self.h,-self.l)

    def __sub__(self,y):
        return self+(-y)

    def __mul__(self,y):
        v=[a*b for a in (self.l,self.h) for b in (y.l,y.h)]
        return Box(min(v)//Q,updiv(max(v),Q))

    def times(self,n):
        check(n>=0,"negative factor")
        return Box(n*self.l,n*self.h)

    def div(self,n):
        check(n>0,"nonpositive divisor")
        return Box(self.l//n,updiv(self.h,n))

    def ratio(self,y):
        check(self.l>=0 and y.l>0,"nonpositive ratio")
        return Box(Q*self.l//y.h,updiv(Q*self.h,y.l))

    def sqrt(self):
        check(self.l>=0,"invalid square root")
        return Box(isqrt(Q*self.l),isqrt(Q*self.h)+1)


one=Box(Q)
root2=one.times(2).sqrt()


def atan(x):
    check(0<=x.l<=x.h<=3*Q//10,"Taylor range")
    y=x*x
    power=x
    s=Box(0)
    for k in range(100):
        term=power.div(2*k+1)
        s=s-term if k%2 else s+term
        power=power*y
    # Through -x^199/199, then the next positive term.
    return Box(s.l,(s+power.div(201)).h)


PI=atan(one.div(5)).times(16)-atan(one.div(239)).times(4)


def data(z):
    theta=atan(z)
    r=root2*z
    W=PI.div(2)-atan(r).times(2)+root2*theta
    F=one-r+z*theta
    G=F+one+z*theta
    S=(one+(z*z).times(2))*W-F*G
    return S,W,F,G


def certified():
    a,b=0,Q//5
    check(data(Box(a))[0].h<0<data(Box(b))[0].l,"initial signs")
    for _ in range(214):
        m=(a+b)//2
        S=data(Box(m))[0]
        if S.h<0:
            a=m
        elif S.l>0:
            b=m
        else:
            raise ArithmeticError("bisection requires more precision")
    check(data(Box(a))[0].h<0<data(Box(b))[0].l,"terminal signs")
    z=Box(a,b)
    _,W,F,G=data(z)
    C=(one+(z*z).times(2)).times(2).sqrt().ratio(G)
    C2=F.times(2).ratio(G*W).sqrt()
    check(max(C.l,C2.l)<=min(C.h,C2.h),"two evaluations")
    expected=80558985192073900288930943332093377788851821226839
    check(expected*10**50<C.l<C.h<(expected+1)*10**50,"first 50 digits")
    check(C.l>8055896*10**93,"downward decimal variant not rejected")
    return z,C,W,F.ratio(G)


def report(k,b):
    # Display a lower and upper bound at 60 decimal places.
    L=b.l//10**40
    H=updiv(b.h,10**40)
    def point(v):
        s=str(v).zfill(61)
        return s[:-60]+"."+s[-60:]
    check(H-L<=2,"wide output")
    print(k,point(L),point(H))


if __name__=="__main__":
    for key,box in zip(("z","C","omega","c"),certified()):
        report(key,box)
    print("214 sign-certified bisections. Constant enclosed. Decimal variant rejected.")
