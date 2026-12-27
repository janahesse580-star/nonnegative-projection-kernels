"""First corrections to the two separate logarithmic crossovers.

The horizontal correction in this test is for a scalar maximum only.
"""
from loss_crossover import horizontal, normal, check, mp

def main():
    mp.mp.dps=68
    print("u v j normal_coefficient limit horiz_coefficient limit peak_coefficient")
    for u in (.75,1.,1.25):
        for j in (256,1024,4096,16384):
            n=j**4
            B,ln=normal(j,u,1)
            cn=j*(ln+1/(4*u**4))
            n0=u**-3+9/(32*u**7)
            for v in (.5,1.,2.,None):
                k=int(v*j**3) if v else n
                lh,peak,err=horizontal(n,k,B)
                a=B/(1-B)
                eps=(1/n+1/k)/a**2
                peak_c=(peak-1)/eps
                h0=4/(v*u**2)-1/u**3+4/(u**5*v**2) if v else -2/u**3
                ch=j*(lh+(1/(v*u**3) if v else 0.))
                print("%4.2f %3s %5d %11.7f %11.7f %12.7f %12.7f %11.7f"%(
                    u,v or "eq",j,cn,n0,ch,h0,peak_c))
                if j==16384:
                    check(abs(cn-n0)<.008*n0,"normal coefficient")
                    check(abs(ch-h0)<.015*abs(h0),"horizontal coefficient")
                    check(abs(peak_c+2)<.025,"peak coefficient")
                    check(abs(cn-u**-3)>.5*9/(32*u**7),"omitted rank-one mixing")
                    if v:
                        check(abs(ch-(h0-4/(u**5*v**2)))>2/(u**5*v**2),
                              "missing exponential fourth moment")
    print("PASS separate subleading coefficients and negative controls")

if __name__=="__main__":
    main()
