"""Larger original-section trials and deliberate failures.

The first and second resolutions use different quadratures of the true
normal input. Wrong signs and doubled/missing curvature are tested only
at prescribed terminal samples, never used in the trial optimization.
"""
from horizontal_trials import trial, Ball, check, sqrt

def main():
    print("path n k/n tilt section_extra theory error grid_error")
    peak=.010630996186316295
    counts=terminal=0
    for name,sizes in (("small",(2**17,2**20)),("middle",(2**18,2**24)),
                       ("finite",(2**18,2**24,2**28)),("large",(2**20,2**26)),
                       ("peak",(2**20,2**26))):
        last={}
        for n in sizes:
            b={"small":2/n,"middle":n**(-2/3),"finite":.75/sqrt(n),
               "large":1.75/sqrt(n),"peak":peak*sqrt(2/n)}[name]
            r0,r1=Ball(n,b,0),Ball(n,b,1)
            for ratio in (.25,1.,4.):
                k=int(ratio*n)
                old=trial(r0,k,0)
                l,z,scalar,value,pred,cross,_=trial(r1,k,1)
                delta,err=abs(value-pred),abs(value-old[3])
                counts+=1
                print("%7s %9d %.2f %.8f %.9f %.9f %.4e %.3e"%(
                       name,n,ratio,l,value,pred,delta,err))
                check(err<1.e-4,"resolution sensitivity")
                if n==sizes[-1]:
                    terminal+=1
                    check(delta<.012,"terminal curvature")
                    check(delta<last[ratio],"no progress")
                    check(min(abs(value),abs(value+pred),abs(value-2*pred))>.025,
                          "missing, reversed, or doubled curvature")
                    if name=="peak" and ratio==1.:
                        check(abs(l-peak)<.0001 and value>.265,
                              "overshoot at critical ratio")
                last[ratio]=delta
    print("trials",counts,"terminal",terminal)
    print("PASS legal input scale trials and deliberate failures")

if __name__=="__main__":
    main()
