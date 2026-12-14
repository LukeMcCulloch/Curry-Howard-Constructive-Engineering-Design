"""Optional, illustrative only. NumPy + Matplotlib."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from math import comb
import numpy as np
from pathlib import Path
import json
from fractions import Fraction
from arch import verify
p = Path(__file__).parent
rows=json.loads((p/"branch.json").read_text(encoding="utf-8-sig"))
records=verify(rows)
fig,(ax,bx)=plt.subplots(2,1,figsize=(10,7),height_ratios=[2,1],layout="constrained")
blue,orange,ink="#00695d","#b5481d","#14283c"
for i,row in enumerate(rows):
    u=np.linspace(0,1,101)
    s=-1+2*(i+u)/len(rows)
    t=sum(float(Fraction(v))*comb(3,k)*u**k*(1-u)**(3-k)
          for k,v in enumerate(row))
    S=18*s*(t-1)
    ax.plot(s,S,color=blue,lw=3)
    ax.plot(s[0],S[0],"o",ms=4,color=ink)
    mid=s[50]
    slope=18*(np.sqrt(810/(9+mid**2)**3)-1)
    ax.plot(mid+np.array([-.06,.06])*(-slope),S[50]+np.array([-.06,.06]),color=ink,alpha=.5)
    bx.fill_between([s[0],s[-1]],0,1e6*float(records[i][0]),color=blue,alpha=.75,edgecolor="white")
for sign in [-1,1]:
    x=sign*np.sqrt(810**(1/3)-9)
    ax.scatter([x],[2*x**3],s=75,color=orange,zorder=5)
    ax.text(x,2*x**3+sign*.075,"Fold",color=orange,ha="center",va="center",weight="bold")
for a in [ax,bx]:
    a.set_xlim(-1.06,1.06)
    a.spines[['right','top']].set_visible(False)
    a.grid(axis="y",alpha=.18)
    a.tick_params(colors=ink)
ax.axhline(0,color=ink,alpha=.3)
ax.set_aspect("equal",adjustable="box")
ax.set_ylim(-.52,.52)
ax.set_ylabel("Normalized downward load")
ax.set_title("Both folds lie on one smooth branch",loc="left",color=ink,weight="bold",fontsize=16)
ax.set_xlabel("Signed crown height x   /   Gray segments show transverse directions, enlarged for visibility")
bx.set_title("Certified bound on |e| by spline span",loc="left",color=ink,weight="bold",fontsize=13)
bx.set_ylabel("Millionths")
bx.set_xlabel("Predictor parameter s")
fig.savefig(p/"atlas.png",dpi=150)

