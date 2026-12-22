"""Exact sign certificates on two equilibrium surface patches. Requires SymPy."""
import sympy as S
from math import comb, isqrt
from fractions import Fraction as F

w,u=S.symbols("w u")
D=10*w*w-1
T=10*w*w-u
G=10*w*(1-w)+u
Q=(1-u)*D*G**2/T**2
K=w-D/T
Qw=S.diff(Q,w)
def du(expr):
    return S.cancel(S.diff(expr,u)-S.diff(expr,w)*S.diff(Q,u)/Qw)

ku=du(K)
J=S.cancel(K+2*u*ku)
ju=du(J)
kq=S.cancel(S.diff(K,w)/Qw)
# w limits, squared-load limits, sign of Q_w and k_u
CASES=[(".86",".875",".1519",".154",-1),(".4",".425","1.423","1.427",1)]
U=F(1,100)
E=F(1,100000)

def check(ok,name):
    if not ok:
        raise ArithmeticError(name)

def bernstein(expr,lo,hi):
    """Map [lo,hi] x [0,1/100] to unit square and convert power basis."""
    P=S.Poly(expr,w,u,domain=S.QQ)
    poly=P.shift_list([S.Rational(lo),0])
    m,n=P.degree_list()
    terms=[(i,j,F(a)*((hi-lo)**i)*U**j/F(comb(m,i)*comb(n,j)))
           for (i,j),a in poly.terms()]
    return [sum(a*comb(k,i)*comb(l,j) for i,j,a in terms if i<=k and j<=l)
            for k in range(m+1) for l in range(n+1)]

def certify(name,expr,lo,hi,expected):
    num,den=S.fraction(S.cancel(expr))
    total=0
    for poly in (num,den):
        b=bernstein(poly,lo,hi)
        check(min(b)>0 or max(b)<0,name+" mixed coefficients")
        expected*=1 if min(b)>0 else -1
        total+=len(b)
    check(expected==1,name+" wrong sign")
    return total

def values(x,y):
    t=10*x*x-y
    v=10*x*x-1
    return (1-y)*v*(10*x*(1-x)+y)**2/t**2,x-v/t

def bracket(a,b,f,sign,n=72):
    check(sign*f(a)<0<sign*f(b),"missing bracket")
    for _ in range(n):
        x=(a+b)/2
        val=sign*f(x)
        if val==0:
            return x,x
        if val<0:
            a=x
        else:
            b=x
    return a,b

def run(case):
    left,right,low,high,s=case
    a,b,l,h=map(F,(left,right,low,high))
    check(a>0 and 10*a*a>1 and b<1 and 0<l<h,"invalid patch")
    signs=[("Q_w",Qw,s),("k_q",kq,-1),("k_u",ku,s),("J_u",ju,s)]
    for x,o in [(a,-s),(b,s)]:
        signs.append(("face",Q.subs(w,S.Rational(x))-S.Rational(h if o>0 else l),o))
    n=sum(certify(key,expr,a,b,sign) for key,expr,sign in signs)
    print("patch",case,"Bernstein coefficients checked",n)
    for q,sign in [(l,1),(h,-1)]:
        for y in (F(0),U):
            lo,hi=bracket(a,b,lambda x: values(x,y)[0]-q,s)
            # K_w has strict sign because K_w=k_q Q_w.
            bound=min((sign if y==0 else s)*values(x,y)[1] for x in (lo,hi))
            check(bound>(0 if y==0 else 10*E),"center or boundary inconclusive")
            print("q",q,"u",y,"signed k lower bound (display)",float(bound))
    lo,hi=bracket(l,h,lambda q:(1+q)**3-10*q,s)
    check(a<1/(1+hi)<=1/(1+lo)<b,"cusp outside patch")
    print("cusp q",lo,hi)
    unit=10**13
    print("cusp p",F(isqrt(int(lo*unit**2)),unit),F(isqrt(int(hi*unit**2))+1,unit))
    # At the wide end of the cusp, exhibit an interior d beyond the force limit.
    q=l if s<0 else h
    d=F(1,25) if s<0 else F(1,40)
    lo,hi=bracket(a,b,lambda x: values(x,d*d)[0]-q,s)
    peak=min(-s*d*values(x,d*d)[1] for x in (lo,hi))
    check(peak>E,"force range not covered by fold")
    print("interior |e| lower bound (display)",float(peak))

if __name__=="__main__":
    for case in CASES:
        run(case)
    for expression in (w-F(1,2),-w):
        try:
            certify("negative control",expression,F(1,4),F(3,4),1)
        except ArithmeticError:
            continue
        raise AssertionError("invalid sign accepted")
    print("PASS: both patches, including e=0.")

