"""Exact Bernstein subdivision experiment, using only rational arithmetic."""
from fractions import Fraction as Q
from arch import require, folds, verify
from pathlib import Path
import json


def split(coeff):
    levels = [coeff]
    while len(levels[-1])>1:
        v = levels[-1]
        levels.append([(a+b)/2 for a,b in zip(v,v[1:])])
    return [v[0] for v in levels], [v[-1] for v in reversed(levels)]


def prove(coeff,depth=0):
    if min(coeff)>0:
        return 0,depth
    require(depth<32 and max(coeff)>0,"unresolved or invalid Jacobian")
    left,right = split(coeff)
    i,d = prove(left,depth+1)
    j,e = prove(right,depth+1)
    return 1+i+j,max(d,e)


def geometry(k):
    # Central span derivative. Blend with identity by k/1024.
    eps = Q(1,2**34)
    r = Q(k,1024)
    b = [(1-r)*(x+eps)/(Q(1,9)+eps)+r for x in (Q(1,9),-Q(2,9),Q(4,9))]
    controls = [Q(0)]
    for v in b:
        controls.append(controls[-1]+v/3)
    require(controls[-1]==1,"endpoints")
    return b,controls


def main():
    base,old = geometry(0)
    require(prove(base)==(16,16),"expected 16 splits")
    print("baseline splits/depth",prove(base))
    # A second checker can prove positivity by completing the square.
    require(base[0]>0 and base[2]>0 and base[0]*base[2]>base[1]**2,"quadratic positivity")
    k = next(i for i in range(1025) if min(geometry(i)[0])>0)
    b,new = geometry(k)
    require(prove(b)==(0,0) and min(geometry(k-1)[0])<=0,"grid threshold")
    # Outside [31/64,32/64] the parameter map is the identity.
    delta = max(abs(x-y) for x,y in zip(old,new))/64
    print("first no-split blend",k,"/1024, min derivative coefficient",float(min(b)))
    print("uniform normalized displacement bound",float(delta))
    records = verify(json.loads(Path(__file__).with_name("branch.json").read_text(encoding="utf-8-sig")))
    cap = Q(365,1000)
    require(records and folds()[1][1]<cap,"cap failed")
    print("both maps accepted; normalized peak load below",cap)


if __name__=="__main__":
    main()

