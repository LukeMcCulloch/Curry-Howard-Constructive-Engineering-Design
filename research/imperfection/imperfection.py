"""A local branch atlas with exact rational intervals. Python 3.10+, standard library."""
from fractions import Fraction as F
from dataclasses import dataclass
import math

def check(ok,msg):
    if not ok:
        raise ArithmeticError(msg)

@dataclass(frozen=True)
class I:
    lo: F
    hi: F = None
    def __post_init__(self):
        object.__setattr__(self,"lo",F(self.lo))
        object.__setattr__(self,"hi",F(self.lo if self.hi is None else self.hi))
        check(self.lo<=self.hi,"empty interval")
    def __add__(self,v):
        v=iv(v)
        return I(self.lo+v.lo,self.hi+v.hi)
    __radd__=__add__
    def __neg__(self):
        return I(-self.hi,-self.lo)
    def __sub__(self,v):
        return self+(-iv(v))
    def __rsub__(self,v):
        return iv(v)+(-self)
    def __mul__(self,v):
        v=iv(v)
        b=[x*y for x in (self.lo,self.hi) for y in (v.lo,v.hi)]
        return I(min(b),max(b))
    __rmul__=__mul__
    def __truediv__(self,v):
        v=iv(v)
        check(v.sign(),"division across zero")
        return self*I(1/v.hi,1/v.lo)
    def __rtruediv__(self,v):
        return iv(v)/self
    def sign(self):
        return int(self.lo>0)-int(self.hi<0)
    def halves(self):
        m=(self.lo+self.hi)/2
        return I(self.lo,m),I(m,self.hi)
    def point(self):
        return I((self.lo+self.hi)/2)
    def overlaps(self,v):
        return self.lo<=v.hi and v.lo<=self.hi

def iv(v):
    return v if isinstance(v,I) else I(v)

E=F(1,100000)
CUT=F(1,500)
EDGE=F(1,10)
CASES=[(I(".84",".89"),I(".1519",".154"),1),
       (I(".39",".44"),I("1.423","1.427"),-1)]


def A(w,d):
    return (10*w*w-d*d)*(w-E/d)-10*w*w+1


def Aw(w,d):
    return 30*w*w-20*w*(1+E/d)-d*d


def contract(W,d):
    # Uniform sign bracket followed by interval Newton for each d.
    sign=Aw(W,d).sign()
    check(sign and A(I(W.lo),d).sign()==-sign and A(I(W.hi),d).sign()==sign,
          "w chart lacks a unique root")
    w=W
    for _ in range(5):
        m=w.point()
        b=m-A(m,d)/Aw(w,d)
        # Round outward on a rational grid to control operand size.
        scale=10**24
        w=I(max(w.lo,F(math.floor(b.lo*scale),scale)),
            min(w.hi,F(math.ceil(b.hi*scale),scale)))
    return w


def jet(W,d):
    w=contract(W,d)
    a=Aw(w,d)
    wp=-(-2*d*w+E+10*w*w*E/(d*d))/a
    wpp=-((60*w-20*(1+E/d))*wp*wp+2*(20*w*E/(d*d)-2*d)*wp
           -2*w-20*w*w*E/(d*d*d))/a
    U=1-d*d
    V=10*w*w-1
    L=1-10*E*w/d
    check(min(U.lo,V.lo,L.lo)>0,"invalid chart")
    lp=-10*E*(wp/d-w/(d*d))
    lpp=-10*E*(wpp/d-2*wp/(d*d)+2*w/(d*d*d))
    q=U*L*L/V
    # First and second derivatives of log(q).
    g=-2*d/U+2*lp/L-20*w*wp/V
    gp=-2*(1+d*d)/(U*U)+2*(lpp/L-(lp/L)*(lp/L)) \
       -20*(wp*wp+w*wpp)/V+(20*w*wp/V)*(20*w*wp/V)
    return q,g,gp


def exclude(W,band,d=I(-CUT,CUT),depth=0):
    # Division-free in d. Necessary relations obtained by eliminating E/d.
    T=10*W*W-d*d
    V=10*W*W-1
    G=10*W-10*W*W+d*d
    if (d*(T*W-V)-E*T).sign() or not ((1-d*d)*V*G*G/(T*T)).overlaps(band):
        return 1
    check(depth<28,"unresolved center box")
    return sum(exclude(w,band,d,depth+1) for w in W.halves())


def segments(W,d,depth=0):
    _,g,gp=jet(W,d)
    if g.sign():
        return [(d,g.sign())]
    if gp.sign():
        left=jet(W,I(d.lo))[1].sign()
        right=jet(W,I(d.hi))[1].sign()
        if left and right:
            if left==right:
                return [(d,left)]
            return [(d,0)]
    check(depth<22,"stationary point unresolved")
    return sum((segments(W,h,depth+1) for h in d.halves()),[])


def run(W,band,side):
    print("squared load",band,"central exclusion leaves",exclude(W,band))
    total=0
    for d in (I(-EDGE,-CUT),I(CUT,EDGE)):
        parts=segments(W,d)
        turns=[x for x,k in parts if not k]
        check(len(turns)==int(side==d.sign()),"unexpected number of turns")
        ends=[(jet(W,I(x))[0]-band).sign() for x in (d.lo,d.hi)]
        check(all(ends),"load hits boundary")
        # Degree of (A, q-Q) on the rectangle, then restore orientation.
        transformed=Aw(W,d).sign()*(ends[0]-ends[1])//2
        index=-d.sign()*transformed
        check(index==(0 if turns else -1),"degree mismatch")
        total+=index
        print("side",d.sign(),"pieces",len(parts),"end signs",ends,"physical degree",index)
        if turns:
            x=turns[0]
            check(ends==[-side,-side] and jet(W,x)[2].sign()==-side,"wrong extremum")
            for _ in range(38):
                s=jet(W,x.point())[1].sign()
                check(s,"precision exhausted")
                x=x.halves()[int(s==side)]
            q=jet(W,x)[0]
            check(band.lo<q.lo<=q.hi<band.hi,"turn outside band")
            n=10**11
            p=I(F(math.isqrt(int(q.lo*n*n)),n),F(math.isqrt(int(q.hi*n*n))+1,n))
            print("d interval",x,"p interval",p,"approx",float(p.lo),float(p.hi))
    check(total==-1,"index balance")


if __name__=="__main__":
    for case in CASES:
        run(*case)
    try:
        I(1)/I(-1,1)
    except ArithmeticError:
        print("unsafe division rejected")
    else:
        raise AssertionError("bad division")

