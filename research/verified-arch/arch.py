"""Exact rational checker for a two-bar arch. Python 3.10+, standard library."""
from fractions import Fraction as Q
from math import comb, isqrt, sqrt
import json
from pathlib import Path
import sys

def require(condition, message):
    if not condition:
        raise ValueError(message)


def enclose(q, power=2, scale=10**14):
    # Rational bounds for a nonnegative square or cube root.
    require(q >= 0, "negative radicand")
    n = int(q * scale**power)
    if power == 2:
        lo = isqrt(n)
    else:
        lo, hi = 0, 2*scale
        while hi**power <= n:
            hi *= 2
        while hi-lo > 1:
            m = (hi+lo)//2
            if m**power <= n:
                lo = m
            else:
                hi = m
    return Q(lo,scale), Q(lo+1,scale)


def product(a,b):
    # Bernstein coefficients of a product on the same span.
    m,n = len(a)-1,len(b)-1
    c = [Q(0)]*(m+n+1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            c[i+j] += x*y*Q(comb(m,i)*comb(n,j),comb(m+n,i+j))
    return c


def proposal(n):
    # Untrusted floating-point Hermite predictor, converted to exact rationals.
    h = Q(2,n)
    def jet(x):
        z = 9+x*x
        t = Q(round(sqrt(10/float(z))*10**10),10**10)
        return t,-x*t/z
    spans = []
    for i in range(n):
        a,b = -1+i*h,-1+(i+1)*h
        t,d = jet(a)
        u,e = jet(b)
        spans.append([str(v) for v in (t,t+d*h/3,u-e*h/3,u)])
    return spans


def verify(spans, rho=Q(1,10000), c=None):
    require(len(spans)>0 and rho>0 and (c is None or c>0),"invalid chart")
    h = Q(2,len(spans))
    prev = None
    records = []
    for i,raw in enumerate(spans):
        t = list(map(Q,raw))
        require(len(t)==4 and min(t)>0,"invalid ratio controls")
        if prev is not None:
            require(prev[-1]==t[0] and prev[-1]-prev[-2]==t[1]-t[0],"broken C1 join")
        if i==0 or i==len(spans)-1:
            require((i!=0 or t[0]==1) and (i!=len(spans)-1 or t[-1]==1),"end")
        prev = t
        x = [-1+i*h,-1+(i+1)*h]
        S = [18*v for v in product(x,[y-1 for y in t])]
        dS = [4*(b-a)/h for a,b in zip(S,S[1:])]
        slopes = (min(dS),max(dS)) if c is None else (c,c)
        curvature = max(3*abs(b-a)/h for a,b in zip(dS,dS[1:]))
        if c is None:
            require(curvature*rho<1,"curvature too high")
        else:
            require(1+c*min(dS)>0,"chart coordinate reverses")
        z = [v+9 for v in product(x,x)]
        defect = max(abs(v-10) for v in product(z,product(t,t)))
        xmax = max(map(abs,x))
        true_min = enclose(10/(9+xmax*xmax))[0]
        residual = 18*xmax*defect/(9*(min(t)+true_min))
        # e -> S+e-f(s-ce), derivative 1+c f'(s-ce)
        reach = max(map(abs,slopes))*rho
        xmin = max(Q(0),x[0],-x[1])
        zmax = 9+(xmax+reach)**2
        zmin = 9+max(Q(0),xmin-reach)**2
        fp = [18*(enclose(810/zmax**3)[0]-1),18*(enclose(810/zmin**3)[1]-1)]
        derivatives = [1+a*b for a in slopes for b in fp]
        dmin,dmax = min(derivatives),max(derivatives)
        require(dmin>0,"transverse derivative may vanish")
        radius = residual/dmin
        require(radius<rho,f"Newton inclusion failed on span {i}")
        records.append((radius,dmin,dmax,min(dS)))
    return records


class Domains:
    """Aliases share an interval. Narrowing propagates to all aliases."""
    def __init__(self,**boxes):
        self.box = {k:list(map(Q,v)) for k,v in boxes.items()}

    def meet(self,k,lo,hi):
        a,b = self.box[k]
        new = [max(a,lo),min(b,hi)]
        require(new[0]<=new[1],"empty domain "+k)
        self.box[k][:] = new

    def unify(self,a,b):
        self.meet(a,*self.box[b])
        old = self.box[b]
        for name,val in self.box.items():
            if val is old:
                self.box[name] = self.box[a]


def folds():
    # Positive half by symmetry. z=9+x^2, z^3=810.
    D = Domains(x=(0,1),z=(0,100),stiffness_arg=(1,50),target=(810,810))
    D.unify("z","stiffness_arg")
    for _ in range(3):
        a,b = D.box["x"]
        D.meet("z",9+a*a,9+b*b)
        a,b = D.box["stiffness_arg"]
        D.meet("target",a**3,b**3)
        a,b = D.box["target"]
        D.meet("stiffness_arg",enclose(a,3)[0],enclose(b,3)[1])
        a,b = D.box["z"]
        D.meet("x",enclose(a-9)[0],enclose(b-9)[1])
    x,y = D.box["x"]
    require(0<x<=y<1 and (9+x*x)**3<=810<=(9+y*y)**3,"fold bracket")
    # At a fold t=z/9, so f=2*x^3.
    return (x,y),(2*x**3,2*y**3)


def main():
    path = Path(__file__).with_name("branch.json")
    if "--propose" in sys.argv:
        print(json.dumps(proposal(16),indent=2))
        return
    spans = json.loads(path.read_text(encoding="utf-8-sig"))
    records = verify(spans)
    print("spans",len(records),"worst Newton radius",float(max(r[0] for r in records)),
          "minimum transverse derivative bound",float(min(r[1] for r in records)))
    fixed = verify(spans,c=Q(1,8))
    print("fixed direction comparison",float(max(r[0] for r in fixed)))
    for box in folds():
        print("positive fold interval",*[f"{float(v):.15g}" for v in box])
    for n in (4,8,16,32):
        try:
            cert = verify(proposal(n))
        except ValueError as error:
            print(n,error)
        else:
            print(n,"accepted",float(max(r[0] for r in cert)))
    for bad in ("control","seam","radius"):
        trial = [row[:] for row in spans]
        if bad=="control":
            trial[0][1]="3"
        if bad=="seam":
            trial[1][0]="1"
        try:
            verify(trial,Q(1,10**12) if bad=="radius" else Q(1,10000))
        except ValueError as error:
            print("rejected",bad,error)
        else:
            raise AssertionError(bad)


if __name__=="__main__":
    main()

