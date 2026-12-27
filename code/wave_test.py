"""Exact rational checks of the three-dimensional wave identity.

All returned integrals are divided by pi. Frequency space uses products
of ball multipliers, expanded into regularized sine and cosine integrals.
Physical space integrates the two radial variables after averaging the
angle. See docs/Verification.md for the formulas. No dependencies.
"""
from fractions import Fraction as F


def check(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def primitive(r,s,a,b,c):
    # Mixed primitive of r*s*(a*r+b*s+c)_+.
    z = max(F(0), a*r+b*s+c)
    return (r*s*z**3/(6*a*b)-s*z**4/(24*a*a*b)
            -r*z**4/(24*a*b*b)+z**5/(120*a*a*b*b))


def physical(R,S,d):
    # The angular-length formula is (d-|r-s|)_+ - (d-r-s)_+.
    d = abs(d)
    def rect(a,b,c):
        return (primitive(R,S,a,b,c)-primitive(R,F(0),a,b,c)
                -primitive(F(0),S,a,b,c)+primitive(F(0),F(0),a,b,c))
    return (rect(1,-1,d)-2*rect(1,-1,0)+rect(1,-1,-d)-rect(-1,-1,d))


def frequency(R,S,d):
    # integral S_R(u)*S_S(u)*cos(d*u)/(pi*u**6) over positive u
    # with S_R=sin(Ru)-Ru*cos(Ru); Taylor terms cancel in each product.
    def prod(w):
        def c6(t):
            return -abs(t)**5/240
        def s5(t):
            return t*abs(t)**3/48
        def c4(t):
            return abs(t)**3/12
        return (c6(R-S+w)-c6(R+S+w)
                -(R+S)*s5(R+S+w)-(S-R)*s5(R-S+w)
                +R*S*(c4(R-S+w)+c4(R+S+w)))/2
    return (prod(d)+prod(-d))/2


def evaluate(shells):
    result = [F(0),F(0),F(0)]
    checks = 0
    for low,high,f,h in shells:
        a = h/6
        for left,right,g,j in shells:
            b = j/6
            row = [F(0),F(0),F(0)]
            for R,sgn0 in [(high,1),(low,-1)]:
                for S,sgn1 in [(right,1),(left,-1)]:
                    coeff = f*g*sgn0*sgn1
                    row[0] += coeff*288*(frequency(R,S,F(0))-frequency(R,S,a)
                                         -frequency(R,S,b)+frequency(R,S,a-b))
                    row[1] += coeff*72*(physical(R,S,a)+physical(R,S,b)-physical(R,S,a-b))
                    row[2] += coeff*72*(physical(R,S,a)+physical(R,S,b))
            check(row[0]==row[1] and row[2]>=row[1],"shell pair")
            result = [p+q for p,q in zip(result,row)]
            checks += 1
    check(0<result[0]<result[2],"nontrivial example")
    check(result[0]!=result[1]/2,"wrong Fourier factor went undetected")
    print(checks,"ordered pairs, frequency = physical =",result[0])
    print("upper bound after dropping difference kernel =",result[2])
    return result


def main():
    cuts = [F(0),F(1,640),F(1,128),F(1,30),F(1,8),F(1)]
    values = list(map(F,[1,3,2,1,2]))
    heights = [F(1,150),-F(1,200),F(1,300),F(0),-F(1,200)]
    for scale in (F(1),F(1,8)):
        print("height scale",scale)
        tests = list(zip(cuts,cuts[1:],values,[a*scale for a in heights]))
        evaluate(tests)
    print("50 rational shell checks passed. Wrong factor and missing kernel rejected.")


if __name__ == "__main__":
    main()
