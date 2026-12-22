"""Plot rounded trace centers. Run dynamics.py first."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from pathlib import Path
out=Path(__file__).resolve().parent
ink,sea,rust,gray="#182f46","#00776e","#ad421c","#526a80"
plt.rcParams.update({"font.size":11,"text.color":ink,"axes.labelcolor":ink,
    "axes.spines.right":False,"axes.spines.top":False,"xtick.color":ink,"ytick.color":ink,
    "axes.edgecolor":"#becbd2","axes.titleweight":"bold"})

fig,(a,b)=plt.subplots(1,2,figsize=(11,5.1),gridspec_kw={"width_ratios":[1,1.38]},layout="constrained")
a.plot([-1,0,1],[0,3,0],color=gray,lw=1.5,ls="--")
a.scatter([-1,1],[0,0],marker="^",color=ink,s=72,zorder=5)
a.axhline(0,color=gray,ls=":",lw=1)
b.axhline(0,color=gray,ls=":",lw=1)
b.axvspan(0,20,color="#eef2f5")
b.text(10,3.4,"Ramp",ha="center")
b.text(80,3.4,"Load held constant",ha="center")
for code,col in [(10,sea),(13,rust)]:
    t,p,x,y,err=np.loadtxt(out/f"trace{code}.csv",delimiter=",",skiprows=1).T
    a.plot(x,y,color=col,lw=2.7)
    a.scatter(x[-1],y[-1],color=col,s=48)
    b.plot(t,y,color=col,lw=2.7,label=f"Final load {code/10:.1f}")
    for ax,coord in [(a,x),(b,t)]:
        j=np.where(y<0)[0][0]
        at=np.interp(0,y[j-1:j+1][::-1],coord[j-1:j+1][::-1])
        ax.scatter(at,0,s=55,color=col,zorder=7,edgecolors="white")
    b.annotate(f"t ≈ {at:.1f}",(at,0),xytext=(9,9),textcoords="offset points",color=col,weight="bold")
a.set_title("Path of the crown",loc="left")
a.set_aspect("equal")
a.set(xlabel="Sideways position X",ylabel="Height Y",ylim=(-4.9,3.9),xlim=(-1.6,3.6))
a.text(-1.25,-.58,"Pins",color=gray)
a.text(.28,3.01,"Start",weight="bold")
b.set_title("When the crown crosses the support line",loc="left")
b.set(xlabel="Dimensionless time",ylabel="Height Y",xlim=(0,160),ylim=(-4.9,3.9))
b.legend(loc="lower center",bbox_to_anchor=(.57,.785),framealpha=.97,ncol=2,fontsize=10)
fig.savefig(out/"paths.png",dpi=160)
plt.close(fig)

# Static slices from the closed-form load map, evaluated numerically for display.
from scipy.optimize import brentq
fig,axes=plt.subplots(1,2,figsize=(11,4.2),layout="constrained")
for ax,(p,lo,hi,s) in zip(axes,[(.3901,.86,.875,-1),(1.1942,.4,.425,1)]):
    d=np.linspace(-.1,.1,1401)
    u=d*d
    def q(w,y):
        return (1-y)*(10*w*w-1)*(10*w*(1-w)+y)**2/(10*w*w-y)**2
    w=np.array([brentq(lambda a:q(a,y)-p*p,lo,hi) for y in u])
    e=1e5*d*(w-(10*w*w-1)/(10*w*w-u))
    x=np.sqrt(10)*w*d
    ax.plot(x,e,color=ink,lw=2.5)
    ax.axhline(0,ls="--",color=gray)
    for j in np.where(np.diff(np.signbit(e)))[0]:
        mid=abs(x[j])<.005
        label=("Stable" if s<0 else "Maximum") if mid else "Saddle"
        color=sea if label=="Stable" else rust
        ax.scatter(x[j],0,color=color,s=78,zorder=5)
        ax.annotate(label,(x[j],0),xytext=(0,13 if mid else -23),textcoords="offset points",
                    ha="center",color=color,weight="bold",fontsize=10,bbox=dict(facecolor="white",edgecolor="none",pad=1))
    ax.set_title(f"Downward load p = {p}")
    ax.set(xlabel="Sideways position X",ylim=(-1,1))
axes[0].set_ylabel("Sideways force e / 0.00001")
fig.savefig(out/"stability.png",dpi=160)

