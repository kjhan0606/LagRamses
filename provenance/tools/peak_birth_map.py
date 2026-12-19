"""Partition the force difference by final mesh geometry without a tolerance cut."""
import json
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np

from peak_birth_fields import N, RUNS, load, norm

reference=json.loads(Path("reference.json").read_text())["early"]
fields,depths,stats=zip(*(load("early",steps) for steps in RUNS),strict=True)


def touching_leaves(changed,level):
    # Include entire face neighbours across periodic boundaries on each native tree.
    faces=np.zeros_like(changed)
    for axis in range(3):
        for shift in (-1,1):
            faces |= np.roll(changed,shift,axis)
    result=np.zeros_like(faces)
    for lev in range(3,8):
        n=2**lev
        width=N//n
        hit=(faces & (level==lev)).reshape(n,width,n,width,n,width).any(axis=(1,3,5))
        for axis in range(3):
            hit=hit.repeat(width,axis=axis)
        result |= hit
    return result & ~changed


def analyse(i):
    a,b=fields[i:i+2]
    da,db=depths[i:i+2]
    delta=a[2:]-b[2:]
    change=da!=db
    near=touching_leaves(change,da) | touching_leaves(change,db)
    far=~(near|change)
    equal=touching_leaves(np.zeros_like(change),da)
    assert not equal.any() and np.all(change.astype(int)+near+far==1)
    dg2=np.sum(delta**2,axis=0)
    g2=np.sum(b[2:]**2,axis=0)
    np.testing.assert_allclose(np.sqrt(dg2.sum()/g2.sum()),
                               reference["relative_errors"]["box"][i]["g"],rtol=1e-10)
    partitions={}
    for label,mask in (("different",change),("neighbour",near),("other",far)):
        partitions[label]=dict(volume=mask.mean(),gas_fraction=b[0,mask].sum()/b[0].sum(),
            norm_fraction=dg2[mask].sum()/dg2.sum(),
            force_difference=np.sqrt(dg2[mask].sum()/g2[mask].sum()))
    for key in ("volume","gas_fraction","norm_fraction"):
        np.testing.assert_allclose(sum(r[key] for r in partitions.values()),1.,atol=1e-13,rtol=0)
    transitions={}
    for p,q in np.unique(np.column_stack((da[change],db[change])),axis=0):
        mask=(da==p)&(db==q)
        transitions[f"{p} to {q}"]=dict(volume=mask.mean(),norm_fraction=dg2[mask].sum()/dg2.sum())
    # Common projected pixel area. The denominator is uniform across the image.
    image=np.sqrt(dg2.mean(axis=2)/g2.mean())*100
    return dict(partitions=partitions,transitions=transitions,
                rms_amplitude_change=norm(a[2:])/norm(b[2:])-1,
                vector_difference=norm(delta)/norm(b[2:])), image, change.any(axis=2)


mpl.rcParams.update({"font.size":10,"axes.linewidth":.8,"pdf.fonttype":42})
fig=plt.figure(figsize=(7.65,3.9))
grid=fig.add_gridspec(1,3,width_ratios=[1,1,.052],wspace=0,left=.092,right=.902,bottom=.155,top=.92)
axes=[fig.add_subplot(grid[0,i]) for i in (0,1)]
results={}
for i,ax in enumerate(axes):
    steps=stats[i]["steps"]
    record,values,changed=analyse(i)
    results[str(steps)]=record
    image=ax.imshow(values.T,origin="lower",extent=(-.5,.5,-.5,.5),interpolation="nearest",
                    norm=mpl.colors.LogNorm(vmin=.001,vmax=100),cmap="magma")
    xy=(np.arange(N)+.5)/N-.5
    ax.contour(xy,xy,changed.T,levels=[.5],colors="#49fbeb",linewidths=.85)
    ax.add_patch(Rectangle((-.0625,-.0625),.125,.125,fill=False,edgecolor="white",lw=.85,ls="--"))
    ax.text(.045,.945,f"{steps} vs {2*steps} steps",color="white",transform=ax.transAxes,va="top")
    ax.set_xlabel(r"$(x-x_c)/L$")
    ax.set_xticks([-.4,-.2,0,.2,.4])
    ax.set_yticks([-.4,-.2,0,.2,.4])
    ax.tick_params(direction="in",top=True,right=True,color="white",labelleft=i==0)
    for spine in ax.spines.values():
        spine.set_color("white")
axes[0].set_ylabel(r"$(y-y_c)/L$")
cax=fig.add_subplot(grid[0,2])
cax.set_position([.895,axes[1].get_position().y0,.018,axes[1].get_position().height])
bar=fig.colorbar(image,cax=cax)
bar.ax.set_title(r"$\Delta g$ (%)",pad=8,fontsize=10)
fig.savefig("force.pdf",bbox_inches="tight",pad_inches=.08)
fig.savefig("force.png",bbox_inches="tight",pad_inches=.08,dpi=165)
print(json.dumps(results,indent=2,allow_nan=False))
