"""Pure integer certificate of the curvature maximum (standard library only).

Intervals store their lower and upper endpoints in units of 2**(-192).
No special functions or rounded floating point numbers are used.
"""
from fractions import Fraction as Q
from functools import lru_cache
from math import factorial, isqrt

S=1<<192

def require(test):
    if not test:
        raise ArithmeticError("unproved rational inequality")

class Box:
    def __init__(self,lo,hi):
        self.a=lo
        self.b=hi
        require(type(lo) is int and type(hi) is int and lo<=hi)
    def __add__(self,y):
        y=box(y)
        return Box(self.a+y.a,self.b+y.b)
    __radd__=__add__
    def __neg__(self):
        return Box(-self.b,-self.a)
    def __sub__(self,y):
        return self+(-box(y))
    def __rsub__(self,y):
        return box(y)+(-self)
    def __mul__(self,y):
        y=box(y)
        p=(self.a*y.a,self.a*y.b,self.b*y.a,self.b*y.b)
        return Box(min(p)//S,-(-max(p)//S))
    __rmul__=__mul__
    def __truediv__(self,y):
        if type(y) is int and y>0:
            return Box(self.a//y,-(-self.b//y))
        y=box(y)
        require(y.a>0)
        return self*Box(S*S//y.b,-(-S*S//y.a))
    def __rtruediv__(self,y):
        return box(y)/self

def box(x):
    if isinstance(x,Box):
        return x
    y=Q(x)*S
    return Box(y//1,-(-y//1))

def hull(x,y):
    return Box(min(x.a,y.a),max(x.b,y.b))

def atan_inv(k):
    s=sum((Q((-1)**j,(2*j+1)*k**(2*j+1)) for j in range(48)),Q(0))
    return hull(box(s),box(s+Q(1,97*k**97)))

# Machin's formula. The two integer square roots round in opposite directions.
pi=16*atan_inv(5)-4*atan_inv(239)
invroot=1/Box(isqrt(pi.a*S),isqrt(pi.b*S)+1)

N=110
require(9**(N+1)*S<factorial(N+1))
require(3*S<3**(2*N+1))
unit=Box(-1,1)
def neglog(x):
    # 2*atanh(t). For 1/2<=x<=1, t<=1/3.
    t=(1-x)/(1+x)
    y=t*t
    out=box(0)
    for j in range(N-1,-1,-1):
        out=box(1)/(2*j+1)+y*out
    return 2*t*out+unit

@lru_cache(None)
def ends(z0):
    require(0<=z0<=3)
    z=box(z0)
    y=-z*z
    term=box(1)
    e=term
    integ=term
    for j in range(1,N+1):
        term=term*y/j
        e=e+term
        integ=integ+term/(2*j+1)
    A=box(Q(1,2))+z*invroot*(integ+unit)
    l=(e+unit)*invroot/A
    return l,z+l/2,neglog(A)

def data(a,b):
    # l and -log(A) decrease, b(z) increases.
    l,peak,T=(hull(i,j) for i,j in zip(ends(a),ends(b)))
    v=1-l*peak
    q=v/(2*peak)
    u=T/l-l/4
    # Use the completed square for the sign; differentiate it directly.
    p=2*u-q
    F=1/(4*peak*peak)-l*l/4-l*peak-p*p
    lp=-2*peak*l
    pp=4*peak*(u-q)+v/(2*peak*peak)+lp/2
    dF=-v/(2*peak*peak*peak)-l*lp/2-lp*peak-l*v-2*p*pp
    return F,dF,l,v/2+u*u

def check_cover(a,b,sign,level=0):
    F,dF,_,_=data(a,b)
    done=(F.a>0 if sign==1 else F.b<0 if sign==-1 else dF.a>0)
    if done:
        return 1,level
    require(level<22)
    c=(a+b)/2
    i,d=check_cover(a,c,sign,level+1)
    j,e=check_cover(c,b,sign,level+1)
    return i+j,max(d,e)

def bounds(u,left,right):
    require(box(left).b<u.a and u.b<box(right).a)

def main():
    for a,b,op in [(Q(0),Q(199,100),-1),(Q(199,100),Q(2),0),(Q(2),Q(3),1)]:
        count,level=check_cover(a,b,op)
        print("interval",a,b,"test",op,"leaves",count,"depth",level)
    a=Q('1.99349599757176925657596787449')
    b=a+Q(1,10**29)
    require(data(a,a)[0].b<0<data(b,b)[0].a)
    _,_,l,C=data(a,b)
    bounds(l,".01063099618631629487216963",".01063099618631629487216964")
    bounds(C,".53956232851052091025213391",".53956232851052091025213392")
    print("tilt and value bracketed by integers at 26 decimal places")
    print("PASS rational enclosure and full interval cover")

if __name__=="__main__":
    main()
