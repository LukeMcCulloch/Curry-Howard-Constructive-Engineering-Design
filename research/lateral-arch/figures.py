"""Illustrations and Cartesian cross-check. Requires NumPy and Matplotlib."""
from pathlib import Path
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from lateral import BANDS,isolate
out=Path(__file__).resolve().parent
ink,sea,rust,grey="#162f46","#00776e","#b84619","#607789"
plt.rcParams.update({"font.size":11,"text.color":ink,"axes.labelcolor":ink,
 "axes.spines.right":False,"axes.spines.top":False,"xtick.color":ink,"ytick.color":ink,
 "axes.edgecolor":"#b6c5ce","axes.titleweight":"bold"})
def finish(fig,name):
    fig.savefig(out/name,dpi=155,facecolor="white")
    plt.close(fig)

def forks():
    fig,axes=plt.subplots(1,2,figsize=(11,4.3),layout="constrained",sharey=True)
    fig.suptitle("Two local pitchforks in the steep arch",weight="bold",fontsize=16)
    worst=0.
    for i,(ax,(a,b)) in enumerate(zip(axes,BANDS)):
        qc=float(isolate(a,b)[0])
        pc=np.sqrt(qc)
        ax.axhline(0,color=ink,lw=2)
        q=np.linspace(qc,float(a if i==0 else b),201)
        p=np.sqrt(q)
        m=np.sqrt(10)/(1+q)
        for sign in [-1,1]:
            d=sign*np.sqrt(np.maximum(0,1-q*(m*m-1)))
            x=m*d
            y=p*(m*m-1)
            l,r=np.hypot(x+1,y),np.hypot(x-1,y)
            fx=x-np.sqrt(10)/2*((x+1)/l+(x-1)/r)
            fy=y+p-np.sqrt(10)/2*y*(1/l+1/r)
            worst=max(worst,np.max(abs(fx)),np.max(abs(fy)))
            ax.plot(1000*(p-pc),x,color=sea,lw=3)
        ax.scatter([0],[0],s=60,color=rust,zorder=5)
        ax.set_xlim(1000*(np.sqrt(float(a))-pc),1000*(np.sqrt(float(b))-pc))
        ax.set_title(f"Critical load  {pc:.7f}")
        ax.set_xlabel("Load offset from bifurcation  × 1000")
        ax.grid(alpha=.17)
        for frac,word in zip((.2,.8),("3 local roots","1 local root") if not i else ("1 local root","3 local roots")):
            ax.text(frac,.94,word,transform=ax.transAxes,ha="center",color=grey)
    axes[0].set_ylim(-.15,.185)
    axes[0].set_ylabel("Lateral crown position / half-span")
    print("Largest Cartesian residual on plotted points",worst)
    if worst>1e-12:
        raise AssertionError("Cartesian check failed")
    finish(fig,"forks.png")


def winding():
    fig,axes=plt.subplots(1,2,figsize=(11,4.3),layout="constrained")
    fig.suptitle("One positive turn around the origin",fontsize=16,weight="bold")
    q=float(isolate(*BANDS[0])[0])
    for ax,physical in zip(axes,[False,True]):
        for z0,d0,z1,d1,col in [(.98,-.1,1.02,-.1,ink),(1.02,-.1,1.02,.1,sea),
                                (1.02,.1,.98,.1,rust),(.98,.1,.98,-.1,"#7561a6")]:
            z,d=np.linspace(z0,z1,201),np.linspace(d0,d1,201)
            X,Y=(1+q*z*z-10*q*z*z/(1+q*z)**2-d*d,d*(z-1)) if physical else (z,d)
            ax.plot(X,Y,color=col,lw=2.8)
            ax.annotate("",(X[110],Y[110]),(X[90],Y[90]),arrowprops=dict(arrowstyle="-|>",color=col,mutation_scale=17))
        ax.scatter([0 if physical else 1],[0],s=36,color=ink)
        ax.set_title("Residual plane" if physical else "Boundary of the search box")
        if physical:
            ax.plot([0,.04],[0,0],ls="--",color=grey)
        ax.set_xlabel("First residual" if physical else "Section coordinate z")
        ax.set_ylabel("Second residual" if physical else "Length difference d")
        ax.margins(.13)
    finish(fig,"degree.png")


def truss():
    sys.path.insert(0,str(out.parent/"large-truss"))
    from large_truss import model,elastic,prepare
    data=model((0,.3,.4))
    root=np.sqrt(data[1][:,None])
    Y=root*(elastic(data)[0]-prepare(data)[0])
    h=Y[:,45]+Y[:,47]
    mode=h/np.linalg.norm(h)/root[:,0]
    fig,ax=plt.subplots(figsize=(10,4.9),layout="constrained")
    edges=[((i,j),(i+di,j+dj)) for i in range(15) for j in range(8)
           for di,dj in ((1,0),(0,1),(1,1),(1,-1))
           if i+di<15 and 0<=j+dj<8 and (i or di)]
    for idx in np.argsort(abs(mode)):
        f=mode[idx]/max(abs(mode))
        ax.plot(*zip(*edges[idx]),lw=.6+4*abs(f),alpha=.2+.8*abs(f)**.5,color=sea if f>=0 else rust)
    ax.scatter([0]*8,range(8),c=ink,marker=">",s=44)
    for y in (0,7):
        ax.scatter(14,y,s=74,c=ink,zorder=6)
    ax.set_title("One force redistribution pattern for 48 loads",loc="left",fontsize=16)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.text(0,-.85,"Teal and orange show opposite signs.  Line width scales with force magnitude.",color=grey)
    finish(fig,"truss.png")


if __name__=="__main__":
    forks()
    winding()
    truss()

