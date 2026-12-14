"""Exact pitchfork checks. Run beside ../verified-arch/arch.py or with that file in path."""
from fractions import Fraction as Q
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"verified-arch"))
from arch import Domains, enclose, require

R = Q(10)
BANDS = [(Q(153,1000),Q(154,1000)),(Q(1423,1000),Q(1424,1000))]
LEFT,RIGHT,WIDTH = Q(49,50),Q(51,50),Q(1,10)


def H(q):
    return (1+q)**3-R*q


def C(z,q):
    return 1+q*z*z-R*q*z*z/(1+q*z)**2


def isolate(lo,hi):
    require(H(lo)*H(hi)<0,"need a sign change")
    for _ in range(72):
        m = (lo+hi)/2
        if H(lo)*H(m)<0:
            hi=m
        else:
            lo=m
    require(H(lo)*H(hi)<0,"lost root")
    return lo,hi


def contract(lo,hi):
    # z=1 on the broken branch. w=d^2, u=1+q, v=R*q/u^2.
    D = Domains(q=(lo,hi), u=(1,5),v=(0,R),w=(0,1),square=(0,1),abs_d=(0,1))
    D.unify("square","w")
    for _ in range(4):
        a,b=D.box["q"]
        D.meet("u",1+a,1+b)
        s,t=D.box["u"]
        D.meet("v",R*a/t**2,R*b/s**2)
        j,k=D.box["v"]
        D.meet("w",s-k,t-j)
        f,g=D.box["square"]
        D.meet("abs_d",enclose(f)[0],enclose(g)[1])
        l,h=D.box["abs_d"]
        D.meet("square",l*l,h*h)
        D.meet("v",s-g,t-f)
        D.meet("u",j+f,k+g)
        D.meet("q",s-1,t-1)
        D.meet("q",j*s*s/R,k*t*t/R)
    return D.box["abs_d"]


def bounds(z,a,b):
    # For q in [a,b] at a fixed positive z.
    return 1+a*z*z-R*b*z*z/(1+a*z)**2, 1+b*z*z-R*a*z*z/(1+b*z)**2


def index(a,b,width=WIDTH):
    # F=(C(z,q)-d^2, d(z-1)); all possible boundary ray crossings.
    require(0<a<b and 0<width<1,"domain")
    require((1+b*RIGHT)**3<R or (1+a*LEFT)**3>R,"C_z may vanish")
    l,r = bounds(LEFT,a,b),bounds(RIGHT,a,b)
    mid = bounds(Q(1),a,b)
    require(-width**2<mid[0] and mid[1]<width**2,"horizontal edge ambiguity")
    require((l[1]<0<r[0]) or (r[1]<0<l[0]),"vertical edge ambiguity")
    # At d=0 both vertical crossings are upward in CCW traversal.
    # At z=1 both horizontal crossings have negative first component.
    return int(l[0]>0)+int(r[0]>0)


def count(q):
    # Degree in original (m,d) coordinates equals minus transformed degree.
    slope = 1-R/(1+q)**3
    require(slope*C(Q(1),q)!=0,"singular slice")
    trivial = 1 if C(Q(1),q)>0 else -1
    pair = 2 if C(Q(1),q)>0 else 0
    return [trivial]+[-1]*pair


def main():
    require(Q(10,9)<Q(27,4)<R,"aspect ratio comparison")
    # H' changes sign once for q>=0. The bands straddle that minimum.
    require(3*(1+BANDS[0][1])**2<R<3*(1+BANDS[1][0])**2,"root separation")
    require((1+BANDS[1][1])**2<R,"outside physical domain")
    for a,b in BANDS:
        lo,hi = isolate(a,b)
        p = enclose(lo)[0],enclose(hi)[1]
        print("q bracket",lo,hi)
        print("p bracket",*p,"approx",float(p[0]))
        print("transformed degree",index(a,b),"physical degree",-index(a,b))
        for q in (a,b):
            indices = count(q)
            require(sum(indices)==-index(a,b),"index balance")
            print("q",q,"physical indices",indices)
            if len(indices)==3:
                lower,upper = contract(q,q)
                require(0<lower<=upper<WIDTH,"bad asymmetric enclosure")
                print("|d|",float(lower),float(upper))
            else:
                try:
                    contract(q,q)
                except ValueError as e:
                    require(str(e)=="empty domain w","unexpected contraction error")
                else:
                    raise AssertionError("spurious pair")
        try:
            index(a,b,Q(1,1000))
        except ValueError as e:
            require("ambiguity" in str(e),"unexpected rejection")
        else:
            raise AssertionError("undersized box accepted")
    print("Both undersized boxes rejected; all checks passed.")


if __name__=="__main__":
    main()

