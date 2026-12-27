"""Rational enclosures of the left-endpoint spectral constant.

The shifted Legendre expansion only proposes a test vector. Certification
uses the FULL L2 residual, including the unprojected part of the image.
Only integers and fractions are used in the certificate.
"""
from fractions import Fraction as F
from math import comb, isqrt


def require(ok,msg):
    if not ok:
        raise ArithmeticError(msg)


def sqrt_interval(v, places=42):
    require(v>=0,"negative squared norm")
    q=10**places
    k=isqrt(v.numerator*q*q//v.denominator)
    return F(k,q),F(k+1,q)


def atan_bounds(q):
    # Alternating expansion of atan(1/q).
    lo=sum(F((-1)**i,(2*i+1)*q**(2*i+1)) for i in range(36))
    return lo,lo+F(1,73*q**73)


def pi_bounds():
    l1,h1=atan_bounds(5)
    l2,h2=atan_bounds(239)
    return 16*l1-4*h2,16*h1-4*l2


def cap_bounds(n):
    if n%2:
        l=h=F(1,2)
        i=1
    else:
        pl,ph=pi_bounds()
        l,h=2/ph,2/pl
        i=2
    while i<n:
        l*=F(4*i,i+1)
        h*=F(4*i,i+1)
        i+=2
    return l,h


def proposed_vector(n, size=25):
    # S f(x) = integral_0^x (x-y)^alpha f(1-y) dy on [0,1].
    # L_j(x)=P_j(2*x-1). Columns of image store S L_j in x^(d+l).
    d=F(n+1,2)
    beta=1/d
    moment=[]
    for i in range(size):
        v=d+i
        a=F(1)/(v+1)
        col=[a]
        for j in range(1,size):
            a*=(v-j+1)/(v+j+1)
            col.append(a)
        moment.append(col)
    image=[]
    factors=[beta]
    for i in range(1,size):
        factors.append(factors[-1]*i/(d+i))
    for j in range(size):
        image.append([(-1)**i*comb(j,i)*comb(j+i,i)*factors[i]
                      for i in range(j+1)])
    gram=[[sum(c*moment[i][r] for i,c in enumerate(v))
           for v in image] for r in range(size)]
    require(all(gram[i][j]==gram[j][i] for i in range(size) for j in range(i)),
            "not self-adjoint")
    b=[F(1)]+[F(0)]*(size-1)
    den=10**24
    for step in range(39):
        tmp=[(2*i+1)*sum(a*c for a,c in zip(row,b)) for i,row in enumerate(gram)]
        require(tmp[0]>0,"trial iteration")
        b=[F(round(z*den/tmp[0]),den) for z in tmp]
    return b,gram,image


def dual_bound(n,b,gram,image,p2,ray,upper,second,err):
    # Solve in the finite-dimensional orthogonal complement to propose q.
    # No convergence assumption is used in the final inequalities.
    size=len(b)
    z=[-b[1]/3,F(1)]+[F(0)]*(size-2)
    den=10**24
    q=[F(0)]*size
    def dot(a,b):
        return sum(x*y/(2*i+1) for i,(x,y) in enumerate(zip(a,b)))
    for step in range(36):
        y=[(z[i]+(2*i+1)*sum(v*t for v,t in zip(row,q)))/ray
           for i,row in enumerate(gram)]
        a=dot(b,y)/p2
        q=[F(round((x-a*v)*den),den) for x,v in zip(y,b)]
    a=dot(b,q)/p2
    q=[x-a*v for x,v in zip(q,b)]
    require(dot(q,b)==0,"deflation")
    # Full D = z + (S-ray)q on [0,1].  Here z includes the mean shift.
    poly=[x-ray*y for x,y in zip(z,q)]
    v=[sum(q[j]*image[j][i] for j in range(i,size)) for i in range(size)]
    coeff=[sum(x*y for x,y in zip(row,q)) for row in gram]
    d2=(dot(poly,poly)+2*sum(x*y for x,y in zip(poly,coeff))
        +sum(v[i]*v[j]/(n+2+i+j) for i in range(size) for j in range(size)))
    dp=abs(dot(poly,b)+sum(x*y for x,y in zip(b,coeff)))
    tau=2*err/(ray-second)
    pn=sqrt_interval(p2)[1]
    require(tau*pn<1,"sign")
    # Multiply numerator and denominator of the mean bound by ||p||.
    delta=(dp+pn*tau*(sqrt_interval(d2)[1]+(upper-ray)*sqrt_interval(dot(q,q))[1]))/(1-tau*pn)
    return delta


def certify(n,size=25):
    b,gram,image=proposed_vector(n,size)
    p2=sum(c*c/(2*i+1) for i,c in enumerate(b))
    ray=sum(b[i]*b[j]*gram[i][j] for i in range(size) for j in range(size))/p2
    v=[sum(b[j]*image[j][i] for j in range(i,size)) for i in range(size)]
    image2=sum(v[i]*v[j]/(n+2+i+j) for i in range(size) for j in range(size))
    err=sqrt_interval(image2/p2-ray*ray)[1]
    second=sqrt_interval(F(1,n*(n+1))-ray*ray)[1]
    require(ray>second+err,"separation")
    # All eigenvalues other than the first have modulus <= second.
    # After choosing the sign, the unit test vector is within
    # 2*err/(ray-second) of the positive L2-unit eigenfunction.
    E=2*err*sqrt_interval(p2)[1]/(ray-second)
    Z=b[1]/3
    require(E<min(1,Z),"unresolved moment")
    ml,mh=(Z-E)/(1+E),(Z+E)/(1-E)
    top=ray+err**2/(ray-second)
    md=dual_bound(n,b,gram,image,p2,ray,top,second,err)
    ml=max(ml,Z-md)
    mh=min(mh,Z+md)
    require(0<ml<=mh<1 and top<=ray+err,"intersection")
    cl,ch=cap_bounds(n)
    lower=sqrt_interval((ml/2)**(n+1)/(n*ch*top)**2)[0]
    upper=sqrt_interval((mh/2)**(n+1)/(n*cl*ray)**2)[1]
    return lower,upper,ray,top,ml,mh


def decimal(x,places,up):
    # Exact outward rounding for positive rationals.
    q=10**places
    y=-((-x*q)//1) if up else (x*q)//1
    return f"{y//q}.{y%q:0{places}d}"


def main():
    lpi,hpi=pi_bounds()
    for n in (1,2,3,4,5,7,8,16):
        lo,hi,a,b,m0,m1=certify(n)
        require(lo>0 and hi/lo<1+F(1,10**8),"coefficient too wide")
        if n==1:
            require(a<=2/hpi and b>=2/lpi,"Volterra norm")
            require(lo<=(4-hpi)/2 and hi>=(4-lpi)/2,"one-dimensional constant")
            require(hi<2*lo,"incorrect independent-directions factor")
        require(b<2*a and m1<2*m0,"lost dilation factor")
        print("n =",n,"C in",decimal(lo,19,False),decimal(hi,19,True))
        print("  mean in",decimal(m0,14,False),decimal(m1,14,True))
    print("8 full primal and dual residual certificates. Normalization checks passed.")


if __name__=="__main__":
    main()
