"""Plot the load maps and equilibrium surface. Numerical diagnostics, not the proof."""
from pathlib import Path
import numpy as np
from scipy.optimize import brentq
from sympy import lambdify
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from cusp import CASES,w,u,Q,J,K

out=Path(__file__).resolve().parent
qfun=lambdify((w,u),Q,"numpy")
kfun=lambdify((w,u),K,"numpy")
jfun=lambdify((w,u),J,"numpy")
ink,sea,rust="#16324b","#03766e","#af411e"
plt.rcParams.update({"font.size":11,"text.color":ink,"axes.labelcolor":ink,
    "axes.spines.right":False,"axes.spines.top":False,"xtick.color":ink,"ytick.color":ink,
    "axes.edgecolor":"#bbc9d1","axes.titleweight":"bold"})


def solve(q,d,case):
    a,b,_,_,s=case
    if np.ndim(q)==0 and np.ndim(d)==0:
        return brentq(lambda x:qfun(x,d*d)-q,float(a),float(b),xtol=1.e-15)
    l,h=np.broadcast_arrays(np.asarray(q),np.asarray(d))
    lo=np.full_like(l,float(a),dtype=float)
    hi=np.full_like(l,float(b),dtype=float)
    for _ in range(54):
        mid=(lo+hi)/2
        left=s*(qfun(mid,d*d)-q)<0
        lo,hi=np.where(left,mid,lo),np.where(left,hi,mid)
    return mid


def fold(q,case):
    def j(d):
        return jfun(solve(q,d,case),d*d)
    d=brentq(j,0,.1)
    return d,abs(d*kfun(solve(q,d,case),d*d))


def main():
    fig,axes=plt.subplots(1,2,figsize=(11,4.4),layout="constrained",sharey=True)
    fig.suptitle("How many positions can balance the same two forces?",weight="bold",fontsize=15)
    curves=[]
    old=[(.39026436606,.39026436607),(1.19380830584,1.19380830585)]
    for i,(ax,case) in enumerate(zip(axes,CASES)):
        _,_,l,h,s=case
        l,h=float(l),float(h)
        qc=brentq(lambda q:(1+q)**3-10*q,l,h,xtol=1e-15)
        end=l if s<0 else h
        qs=np.linspace(qc,end,185)
        vals=np.array([(0.,0.)]+[fold(q,case) for q in qs[1:]])
        curves.append((qs,vals))
        def cross(e):
            return np.sqrt(brentq(lambda q:fold(q,case)[1]-e,
                                 qc+s*1e-10,end,xtol=1e-15))
        loads=[cross(e*1e-5) for e in (1,.5,.25,.125)]
        if not old[i][0]<loads[0]<old[i][1]:
            raise ArithmeticError("fixed-force comparison")
        print("patch",i+1,"cusp",np.sqrt(qc),"fold loads at 1,1/2,1/4,1/8 force",loads)
        shifts=abs(np.array(loads)-np.sqrt(qc))
        print("effective exponents",np.log2(shifts[:-1]/shifts[1:]))
        ax.set_facecolor("#eef3f8")
        xx=np.sqrt(qs)
        yy=vals[:,1]*1e5
        ax.fill_between(xx,-yy,yy,color="#a5e0d7")
        for sign in (-1,1):
            ax.plot(xx,sign*yy,color=sea,lw=2.6)
        ax.scatter([np.sqrt(qc)],[0],color=rust,zorder=5)
        ax.scatter([loads[0],loads[0]],[-1,1],marker="s",color=ink,s=32,zorder=5,clip_on=False)
        ax.axhline(0,lw=.9,ls=":",color=ink)
        ax.set(xlim=(np.sqrt(l),np.sqrt(h)),ylim=(-1,1),xlabel="Downward load p")
        ax.ticklabel_format(style="plain",useOffset=False)
        ax.locator_params(axis="x",nbins=4)
        ax.set_title(["First load range","Second load range"][i])
        ax.text(.12 if not i else .84,.59,"3",transform=ax.transAxes,ha="center",weight="bold",fontsize=17)
        ax.text(.83 if not i else .16,.59,"1",transform=ax.transAxes,ha="center",weight="bold",fontsize=17)
        ax.annotate("Cusp",xy=(np.sqrt(qc),0),xytext=(0,7),textcoords="offset points",
                    color=rust,ha="center",va="bottom",fontsize=10)
    axes[0].set_ylabel("Sideways force e  /  0.00001")
    fig.savefig(out/"load-map.png",dpi=160)
    plt.close(fig)

    # The surface is a graph of force over (p,d). Restrict to the certified range.
    fig=plt.figure(figsize=(11,5.2),layout="constrained")
    ax=fig.add_subplot(121,projection="3d")
    case=CASES[0]
    p=np.linspace(.3905,.39185,170)
    d=np.linspace(-.09,.09,230)
    P,D=np.meshgrid(p,d)
    W=solve(P*P,D,case)
    E=D*kfun(W,D*D)
    X=np.sqrt(10)*W*D
    Y=np.sqrt((10*W*W-1)*(1-D*D))
    left,right=np.hypot(X+1,Y),np.hypot(X-1,Y)
    err=max(np.max(abs(X-np.sqrt(10)*((X+1)/left+(X-1)/right)/2-np.sqrt(10)*E)),
            np.max(abs(Y+P-np.sqrt(10)*Y*(1/left+1/right)/2)))
    print("surface Cartesian residual",err)
    if err>1e-11:
        raise ArithmeticError("Cartesian check")
    Z=E*1e5
    Z[abs(D)>.05]=np.nan
    ax.plot_surface((P-.391)*1000,D,np.where(abs(Z)<=1,Z,np.nan),cmap="BrBG",
                    alpha=.55,rstride=3,cstride=3,linewidth=.18,edgecolor="#23455650")
    qs,vals=curves[0]
    keep=np.sqrt(qs)>=.3905
    for sign in (-1,1):
        ax.plot((np.sqrt(qs[keep])-.391)*1000,sign*vals[keep,0],sign*vals[keep,1]*1e5,
                color=rust,lw=3)
    ax.set(xlabel="(p − 0.391) × 1000",ylabel="Half-difference d",zlabel="e / 0.00001")
    ax.view_init(25,-62)
    ax.set_yticks([-.05,0,.05])
    ax.set_zticks([-1,0,1])
    ax.set_xticks([-.5,0,.5])
    ax.set_zlabel("")
    ax.text2D(.03,.87,"Height = e / 0.00001",transform=ax.transAxes,fontsize=9)
    ax.set_title("One continuous surface")
    ax.set_ylim(-.05,.05)
    ax.set_zlim(-1,1)
    bx=fig.add_subplot(122)
    for load,color in [(.3901,sea),(.39174903336927,rust),(.3922,ink)]:
        z=d*kfun(solve(load**2,d,case),d*d)*1e5
        bx.plot(d,z,lw=2.4,color=color,label=f"p = {load:.6f}")
    bx.axhline(.45,ls="--",lw=1,color=ink)
    bx.axvline(0,ls=":",color="#9fb0ba")
    bx.set(xlabel="Signed half-difference of bar lengths d",ylabel="Sideways force e / 0.00001",
           ylim=(-1,1),xlim=(-.085,.085))
    bx.set_title("Slices at fixed downward load")
    bx.legend(loc="lower left",fontsize=9,framealpha=.94)
    fig.savefig(out/"surface.png",dpi=160)


if __name__=="__main__":
    main()

