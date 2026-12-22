"""Validated damped crown dynamics. Standard library, integer fixed-point proof arithmetic."""
import csv
from math import isqrt
from pathlib import Path

S=10**60
R=isqrt(10*S*S)
N=22
B=16   # steps per time unit
TUBE=S//10**6   # bootstrap radius

def check(condition,msg):
    if not condition:
        raise ArithmeticError(msg)

def upper(x,y):
    return -(-x//y)

def mul(a,b):
    c=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            c[i+j]+=x*y
    return c

def dot(a,b,k):
    return sum(a[i]*b[k-i] for i in range(k+1))

def trial(state,p,dp,h):
    # Coefficients on local s in [0,1]. The proposal is untrusted.
    x,y,z,v=([a] for a in state)
    data=[([],[],[],[]) for _ in range(2)]
    for k in range(N+1):
        for sign,(a,l,b,_) in zip((1,-1),data):
            a.append(x[k]+(sign*S if k==0 else 0))
            l.append((dot(a,a,k)+dot(y,y,k))//S)
            if k==0:
                b.append(S*S//isqrt(l[0]*S))
            else:
                b.append(-sum((2*k-i)*l[i]*b[k-i] for i in range(1,k+1))//(2*k*l[0]))
        if k==N:
            break
        fx=sum(dot(a,b,k) for a,l,b,_ in data)*R//(2*S*S)
        fy=sum(dot(y,b,k) for a,l,b,_ in data)*R//(2*S*S)
        den=B*(k+1)
        x.append((z[k]-x[k])//den)
        y.append((v[k]-y[k])//den)
        z.append((fx-z[k]+(h if k==0 else 0))//den)
        v.append((fy-v[k]-(p if k==0 else dp if k==1 else 0))//den)
    return [x,y,z,v],[item[2] for item in data]

def validate(poly,inverse,state,err,p,dp,h):
    # All polynomial identities below are over integers. Scale S per factor.
    x,y,z,v=poly
    check([a[0] for a in poly]==state,"discontinuous trajectory")
    size=len(x)
    den=2*S*S
    sides=[]
    L=0
    # Loads use h=floor(sqrt(10)*S/100000), unit vector factor R/(2S).
    # 1/S allowance for h, 1/S for the two exact unit direction coefficients.
    residual=2
    for sign,b in zip((1,-1),inverse):
        a=x.copy()
        a[0]+=sign*S
        check(b[0]>sum(map(abs,b[1:])),"nonpositive inverse length")
        distance=isqrt(a[0]**2+y[0]**2)-sum(map(abs,a[1:]))-sum(map(abs,y[1:]))-TUBE
        check(distance>0,"possible collapsed bar")
        L+=upper((R+1)*S,2*distance)
        squares=[i+j for i,j in zip(mul(a,a),mul(y,y))]
        defect=mul(squares,mul(b,b))
        defect[0]-=S**4
        residual+=upper(R*sum(map(abs,defect)),2*S**4)
        sides.append((mul(a,b),mul(y,b)))
    for j,(a,c) in enumerate(zip(poly,[z,v,None,None])):
        for k in range(2*size-1):
            term=(a[k] if k<size else 0)+(B*(k+1)*a[k+1] if k+1<size else 0)
            if j<2:
                residual+=abs(term-(c[k] if k<size else 0))
            else:
                force=(h if j==2 else -p) if k==0 else (-dp if j==3 and k==1 else 0)
                raw=den*(term-force)-R*(sides[0][j-2][k]+sides[1][j-2][k])
                residual+=upper(abs(raw),den)
    growth=max(0,upper(L-S,2))
    check(B*S>growth,"step too large")
    newerr=upper((B*err+residual)*S,B*S-growth)
    check(newerr<TUBE,"bootstrap failed")
    return [sum(a) for a in poly],newerr

def capture(state,err,top):
    # Ball around the specified inverted position, radius 1/4.
    c=-(4070984 if top==10 else 4383054)*S//1000000
    # max ||D(unit force sum)|| <= r / (distance to pin - radius)
    r=S//4
    dist=isqrt(S*S+c*c)
    mu=S-upper((R+1)*S,dist-r)
    check(mu>0,"convexity")
    # Vertical gradient c+p-r*c/distance, squared-length radical enclosed.
    g=max(abs(c+top*S//10+upper(-c*(R+1),dist)),
          abs(c+top*S//10+(-c*R)//(dist+1)))+upper(R+1,100000)
    x,y,z,v=state
    delta=abs(x)+abs(y-c)+2*err
    speed=abs(z-x)+abs(v-y)+4*err
    check(delta<r and 2*g*r<mu*r*r//S,"ball/minimum")
    check(2*g*delta+delta**2+speed**2 < mu*r*r//S-2*g*r,"energy barrier")
    print("capture center",c/S,"limit distance below",upper(g*S,mu)/S)
    check(upper(g*S,mu)<S//2000,"loose limit enclosure")

def run(top,stop,biased=True):
    state=[0,3*S,0,3*S]
    err=0
    h=R//100000 if biased else 0
    trace=[]
    crossing=None
    for i in range(stop*B):
        dp=top*S//(200*B) if i<20*B else 0
        p=top*S*min(i,20*B)//(200*B)
        poly,b=trial(state,p,dp,h)
        end,radius=validate(poly,b,state,err,p,dp,h)
        x,y,z,v=poly
        # If height can change sign in this slab, require downward motion throughout.
        if abs(y[0])<=sum(map(abs,y[1:]))+radius:
            slope=[a-bb for a,bb in zip(v,y)]
            check(slope[0]+sum(map(abs,slope[1:]))+2*radius<0,"uncertain crossing")
        if state[1]>err and end[1]<-radius:
            check(crossing is None,"second crossing")
            xwidth=sum(map(abs,x[1:]))+radius
            first,lower,upperx=(1832,2877000,2900000) if top==10 else (678,972,1035)
            check(i==first and lower*S < (x[0]-xwidth)*10**6 and
                  (x[0]+xwidth)*10**6<upperx*S,"crossing enclosure regression")
            crossing=(i/B,(i+1)/B,(x[0]-xwidth)/S,(x[0]+xwidth)/S)
        else:
            check((state[1]>err and end[1]>radius) or
                  (state[1]<-err and end[1]<-radius),"endpoint sign")
        state,err=end,radius
        trace.append(((i+1)/B,(p+dp)/S,end[0]/S,end[1]/S,err/S))
    if not biased:
        # Exact invariant X=0. At y=1 the energy exceeds the enclosed energy at t=20.
        x,y,z,v=state
        check(top==10 and stop==20 and crossing is None and y-err>S,"control")
        energy=(y+err)**2-2*R*isqrt(S*S+(y-err)**2)+2*S*(y+err)+(abs(v-y)+2*err)**2
        barrier=3*S*S-2*(R+1)*(isqrt(2*S*S)+1)
        check(energy<barrier,"no barrier")
        print("zero side force: Y>1 after ramp; energy margin",(barrier-energy)/(2*S*S))
        return trace
    check(crossing is not None,"no snap")
    print("p",top/10,"crossing time and X (rounded)",crossing,"final error bound",err/S)
    capture(state,err,top)
    return trace

if __name__=="__main__":
    start=[0,3*S,0,3*S]
    a,b=trial(start,0,0,0)
    b[0][0]+=S//100
    try:
        validate(a,b,start,0,0,0,0)
    except ArithmeticError as ex:
        check(str(ex)=="bootstrap failed","unexpected rejection")
        print("corrupted length series rejected")
    else:
        raise AssertionError("corruption accepted")
    run(10,20,False)
    for level,stop in [(10,155),(13,60)]:
        trace=run(level,stop)
        with Path(__file__).with_name(f"trace{level}.csv").open("w",newline="") as f:
            writer=csv.writer(f)
            writer.writerow(["time","load","X","Y","error"])
            writer.writerow([0,0,0,3,0])
            writer.writerows(trace)

