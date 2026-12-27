"""Additional certificate for Part I. Full-box Arb and a centered enclosure.

The proof uses P=4*b*l**2*F, r=-4*log(A)-l**2. It does not use
endpoint monotonicity for a box or call either of the two other checkers.
"""
from fractions import Fraction as Q
from flint import arb, ctx

def require(ok, message):
    if not ok:
        raise ArithmeticError(message)

def scalar(t):
    t = Q(t)
    return arb(t.numerator)/t.denominator

def evaluate(z):
    A = (1+z.erf())/2
    l = (-z*z).exp()/(A*arb.pi().sqrt())
    b = z+l/2
    v = 1-l*b
    r = -4*A.log()-l*l
    dl = -2*l*b
    dr = -4*l-2*l*dl
    dv = -dl*b-l*v
    # P = 2 l r v - b r^2 + 2 l^3 (v-2 b^2).
    P = 2*l*r*v-b*r*r+2*l*l*l*(v-2*b*b)
    D = (2*((dl*r+l*dr)*v+l*r*dv)-v*r*r-2*b*r*dr
         +6*l*l*dl*(v-2*b*b)+2*l*l*l*(dv-4*b*v))
    return P, D, l, r, v

def cover(left, right, test):
    stack = [(left, right, 0)]
    cursor, leaves, depth = left, 0, 0
    while stack:
        a, b, d = stack.pop()
        require(a == cursor and b > a, "not a partition")
        ball = scalar(a).union(scalar(b))
        m = (a+b)/2
        mid = scalar(m)
        # The centered form uses the mean value theorem on [a,b].
        slope = evaluate(ball)[1]
        if test == 0:
            good = slope > 0
        else:
            centered = evaluate(mid)[0]+slope*(ball-mid)
            good = test*centered > 0
        if good:
            cursor = b
            depth = max(d,depth)
            leaves += 1
        else:
            require(d < 26, "undecided subinterval")
            stack.extend([(m,b,d+1),(a,m,d+1)])
    require(cursor == right, "incomplete cover")
    return leaves, depth

def bracket(a,b):
    require(evaluate(scalar(a))[0] < 0 and evaluate(scalar(b))[0] > 0,
            "no strict sign change")
    _, _, l, r, v = evaluate(scalar(a).union(scalar(b)))
    return l, v/2+(r/(4*l))**2

def main():
    ctx.prec = 256
    for a,b,test in [(Q(0),Q(199,100),-1),(Q(199,100),Q(2),0),(Q(2),Q(3),1)]:
        cnt,depth = cover(a,b,test)
        print(a,b,{-1:"P<0",0:"P'>0",1:"P>0"}[test],cnt,depth)
    a = Q("1.99349599757176925657596787449")
    step = Q(1,10**29)
    l,C = bracket(a,a+step)
    for v,lower in [(l,"0.01063099618631629487216963"),(C,"0.53956232851052091025213391")]:
        require(scalar(lower)<v<scalar(Q(lower)+Q(1,10**26)), "missed enclosure")
    for lo in (a-step,a+step):
        try:
            bracket(lo,lo+step)
        except ArithmeticError:
            pass
        else:
            raise ArithmeticError("false bracket accepted")
    require(C > scalar("0.53956232851") and l < scalar("0.01063099619"),
            "failed one-sided tests")
    print("PASS 26-place enclosures, both adjacent false brackets rejected")

if __name__ == "__main__":
    main()
