"""Replay a shared rational partition of the Gaussian correction proof.

Default: standard-library integer arithmetic.  --both also verifies every
leaf with Arb.  --emit regenerates the TSV to stdout using both engines.
No test trusts the recursion in either original script, or merely samples
the endpoints.  This file covers the compact part of Part I, Appendix A.
"""
from argparse import ArgumentParser
from fractions import Fraction as Q
from pathlib import Path
import curvature_integer as I

TSV = Path(__file__).resolve().parents[1] / "results" / "curvature-cover.tsv"
HEAD = "left\tright\ttest\tinteger_strict_margin_units_2^-192"
BLOCKS = ((Q(0), Q(199,100), "F<0"), (Q(199,100), Q(2), "dF>0"),
          (Q(2), Q(3), "F>0"))
Z = Q("1.99349599757176925657596787449")
ZR = Z + Q(1,10**29)
L0, L1 = Q(".01063099618631629487216963"), Q(".01063099618631629487216964")
C0, C1 = Q(".53956232851052091025213391"), Q(".53956232851052091025213392")

def require(ok, reason):
    if not ok:
        raise ArithmeticError(reason)

def margin(a,b,test):
    f,g,_,_=I.data(a,b)
    return {"F<0": -f.b, "dF>0": g.a, "F>0": f.a}[test]

def arb_check(a,b,test):
    import curvature_certificate as A
    f,g,_,_=A.values(a,b)
    return {"F<0": f<0, "dF>0": g>0, "F>0": f>0}[test]

def emit():
    print(HEAD)
    # Bisect only after both tests have been considered on the same block.
    for a,b,t in BLOCKS:
        stack=[(a,b,0)]
        while stack:
            x,y,j=stack.pop()
            m=margin(x,y,t)
            if m>0 and arb_check(x,y,t):
                print(x,y,t,m,sep="\t")
                continue
            require(j<25,"subdivision did not converge")
            z=(x+y)/2
            stack.extend(((z,y,j+1),(x,z,j+1)))

def verify(rows,both):
    cursor=Q(0)
    counts=[0,0,0]
    for row in rows:
        left,right,test,stored=row.split("\t")
        a,b=Q(left),Q(right)
        require(cursor==a and a<b,"gap or overlap")
        matches=[i for i,(x,y,t) in enumerate(BLOCKS)
                 if x<=a<b<=y and test==t]
        require(len(matches)==1,"unexpected test or crossing")
        idx=matches[0]
        counts[idx]+=1
        bound=margin(a,b,test)
        require(bound==int(stored) and bound>0,"integer margin")
        if both:
            require(arb_check(a,b,test),"Arb sign")
        cursor=b
    require(cursor==3 and min(counts)>0,"incomplete partition")
    return counts

def bracket(both):
    require(BLOCKS[1][0]<Z<ZR<BLOCKS[1][1],"bracket outside middle")
    require(I.data(Z,Z)[0].b<0<I.data(ZR,ZR)[0].a,"signs at bracket")
    _,_,l,c=I.data(Z,ZR)
    I.bounds(l,L0,L1)
    I.bounds(c,C0,C1)
    if both:
        import curvature_certificate as A
        require(A.values(Z,Z)[0]<0<A.values(ZR,ZR)[0],"Arb bracket")
        _,_,l,c=A.values(Z,ZR)
        require(A.r(L0)<l<A.r(L1) and A.r(C0)<c<A.r(C1),"Arb bounds")
    require(ZR-Z==Q(1,10**29) and L1-L0==C1-C0==Q(1,10**26),"decimal widths")

def main():
    pars=ArgumentParser(description=__doc__)
    opts=pars.add_mutually_exclusive_group()
    opts.add_argument("--emit",action="store_true")
    opts.add_argument("--both",action="store_true")
    args=pars.parse_args()
    if args.emit:
        emit()
        return
    header,*rows=TSV.read_text(encoding="ascii").splitlines()
    require(header==HEAD,"unexpected columns")
    counts=verify(rows,args.both)
    bracket(args.both)
    bad_margin=rows[0].rsplit("\t",1)[0]+"\t0"
    for bad in [rows[1:],[rows[0].replace("F<0","F>0")]+rows[1:],
                [bad_margin]+rows[1:]]:
        try:
            verify(bad,False)
        except ArithmeticError:
            continue
        raise RuntimeError("corrupted certificate accepted")
    print("Shared rational cover",counts,"total",sum(counts))
    print("Verified engines:", "integer and Arb" if args.both else "integer")
    print("Root bracket 1e-29, tilt and maximum brackets 1e-26")
    print("PASS interval coverage, strict signs, root and three corruption tests")

if __name__=="__main__":
    main()
