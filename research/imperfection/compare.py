"""Diagnostic plots. NumPy and Matplotlib only. Run beside imperfection.py."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from pathlib import Path
from imperfection import CASES, E, EDGE, CUT

out=Path(__file__).resolve().parent
ink,teal,rust,grey="#142e46","#00786f","#bd471e","#607589"
plt.rcParams.update({"font.size":11,"text.color":ink,"axes.labelcolor":ink,
 "axes.spines.right":False,"axes.spines.top":False,"xtick.color":ink,"ytick.color":ink,
 "axes.edgecolor":"#bccbd5","axes.titleweight":"bold"})

def setup():
    fig,axes=plt.subplots(1,2,figsize=(10,3.8),layout="constrained")
    for ax,offset in zip(axes,[0,.16]):
        ax.plot([-1,offset,1],[0,3,0],color=teal,lw=4,marker="o",ms=8)
        ax.scatter([-1,1],[-.08,-.08],s=190,marker="^",color=ink)
        ax.plot([0,0],[0,3.5],color=grey,ls=":",zorder=0)
        ax.annotate("",(offset,3.1),(offset,4.1),arrowprops=dict(arrowstyle="-|>",color=ink,lw=2))
        ax.text(offset-.13,3.65,"P",ha="right",weight="bold")
        if offset:
            ax.annotate("",(1.23,3),(offset+.04,3),arrowprops=dict(arrowstyle="-|>",color=rust,lw=2))
            ax.text(.78,3.19,"H",color=rust,weight="bold")
        ax.set_title("Vertical load only" if not offset else "Add a small rightward force")
        ax.set_aspect("equal")
        ax.set(xlim=(-2,2),ylim=(-.35,4.3))
        ax.axis("off")
    fig.text(.5,.01,"Schematic only. Crown offset and lateral arrow exaggerated.",ha="center",color=grey)
    fig.savefig(out/"loads.png",dpi=160)
    plt.close(fig)


def plots():
    fig,axes=plt.subplots(2,2,figsize=(11,7),layout="constrained",sharex="col",sharey="col")
    r=np.sqrt(10.)
    e=float(E)
    worst=0.
    for i,(W,band,side) in enumerate(CASES):
        p0,p1=np.sqrt([float(band.lo),float(band.hi)])
        a,b=axes[:,i]
        q=np.linspace(p0**2,p1**2,2000)
        qc=sorted(x.real for x in np.roots([1,3,-7,1]) if x.real>0)[i]
        q=np.sort(np.append(q,qc))
        m=r/(1+q)
        D=1-q*(m*m-1)
        x=m*np.sqrt(np.maximum(0,D))
        x[D < -1e-12]=np.nan
        a.axhline(0,lw=2.5,color=teal)
        for sign in (-1,1):
            a.plot(np.sqrt(q),sign*x,color=rust,lw=2.5)
        a.scatter(np.sqrt(qc),0,color=ink,zorder=4)
        a.set_title(("First" if not i else "Second")+" load range",fontsize=14)
        b.axhline(0,ls=":",color=grey)
        for sign in (-1,1):
            d=sign*np.linspace(float(CUT),float(EDGE),6000)
            w=np.full_like(d,float(W.point().lo))
            for _ in range(8):
                w-=((10*w*w-d*d)*(w-e/d)-10*w*w+1)/(30*w*w-20*w*(1+e/d)-d*d)
            m=r*w
            y=np.sqrt((m*m-1)*(1-d*d))
            X=m*d
            p=(1-10*e*w/d)*np.sqrt((1-d*d)/(m*m-1))
            l,j=np.hypot(X+1,y),np.hypot(X-1,y)
            fx=X-r/2*((X+1)/l+(X-1)/j)-r*e
            fy=y+p-r*y/2*(1/l+1/j)
            worst=max(worst,np.max(np.abs(fx)),np.max(np.abs(fy)))
            b.plot(p,X,color=rust if sign==side else teal,lw=2.6)
            if sign==side:
                k=np.argmax(side*p)
                b.scatter(p[k],X[k],color=ink,zorder=5)
                b.annotate(f"Fold  {p[k]:.7f}",(p[k],X[k]),xytext=(12*side,14*side),
                           textcoords="offset points",ha="left" if side>0 else "right",fontsize=10)
        for ax in (a,b):
            ax.set_xlim(p0,p1)
            ax.set_ylim(-(.29 if not i else .14),.29 if not i else .14)
            ax.ticklabel_format(style="plain",useOffset=False)
            ax.locator_params(axis="x",nbins=4)
            ax.grid(alpha=.18)
        b.set_xlabel("Normalized downward load p")
    axes[0,0].set_ylabel("Vertical load only\nLateral position X")
    axes[1,0].set_ylabel("With rightward force\nLateral position X")
    fig.savefig(out/"branches.png",dpi=160)
    print("Maximum Cartesian force residual (illustration only)",worst)
    if worst>1e-11:
        raise ArithmeticError("Cartesian cross-check failed")


if __name__=="__main__":
    setup()
    plots()

