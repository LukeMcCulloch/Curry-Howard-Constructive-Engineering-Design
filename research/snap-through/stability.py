"""Use the adjacent cusp certificate to classify static equilibria."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"cusp"))
from cusp import CASES, run, certify, w, u, Q, Qw, D, G, T, F, S

for case in CASES:
    run(case)
    a,b,_,_,s=case
    vmm=1-(1-u)*G/(T*D)
    dx=w-2*u*S.diff(Q,u)/Qw
    for name,expr,sign in [("V_mm",vmm,-s),("dX/dd at fixed p",dx,1)]:
        n=certify(name,expr,F(a),F(b),sign)
        print(name,"sign",sign,"coefficients",n)
    print("outer solutions: saddles; middle:",
          "strict minimum" if s<0 else "strict maximum")

