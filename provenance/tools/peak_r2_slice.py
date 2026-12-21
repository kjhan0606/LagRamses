"""Gas density slices through the same original parent cell at z=99."""
from pathlib import Path
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from lcdm_g434_trace_density import grid

reg = json.loads(Path("draw/fields/coverage.json").read_text())
centre = (np.array(reg["original_xyz"])+reg["shift_xyz"])%256
np.testing.assert_array_equal(centre,[127,128,127])
sel = np.load("draw/fields/origin_L11.npy",allow_pickle=False)
assert sel.sum()==3662336
dx = 100./2048
extent = [-100*dx,100*dx]*2
plt.rcParams.update({"font.size":10,"font.family":"DejaVu Sans","mathtext.fontset":"dejavusans",
                     "axes.linewidth":.7,"xtick.direction":"in","ytick.direction":"in",
                     "xtick.top":True,"ytick.right":True,"axes.unicode_minus":True})
fig,axes = plt.subplots(2,2,figsize=(7.15,7.0))
fig.subplots_adjust(left=.095,right=.895,bottom=.085,top=.902,wspace=0,hspace=0)
fig.suptitle("Initial baryon density at $z=99$",fontsize=14,y=.985)
fig.text(.495,.928,r"Same parent modes   $\cdot$   shared phases in each column   $\cdot$   separate colour scales by row",
         ha="center",fontsize=9)
stats = {}
for i,(b,om,label,unit,limit) in enumerate((("q",.0493017,"QUMOND",1.e-4,3.),("l",.315,r"$\Lambda$CDM",1.e-2,12.))):
    maps = []
    for j,run in enumerate(("draw/prior","draw")):
        x,start = grid(Path(run,b,"ics/level_011/ic_deltab"),99,11,box_mpc_h=100.,omega_m=om)
        assert x.shape==sel.shape
        middle = 8*centre+4-start
        a,c,z = middle
        sl = np.s_[z-4:z+4,c-100:c+100,a-100:a+100]
        ok = sel[sl]
        assert ok.shape==(8,200,200) and np.all(ok==ok[:1])
        assert ok.sum()==441*512
        raw = x[sl].mean(axis=0,dtype=float)
        mean = x[sel].mean(dtype=float)
        plane = np.ma.array((raw-mean)/unit,mask=~ok[0])
        maps.append(plane.compressed())
        ax = axes[i,j]
        im = ax.imshow(plane,origin="lower",extent=extent,vmin=-limit,vmax=limit,
                       cmap="RdBu_r",interpolation="nearest",aspect="auto")
        ax.set_xticks([-4,-2,0,2,4])
        ax.set_yticks([-4,-2,0,2,4])
        ax.tick_params(labelbottom=i==1,labelleft=j==0,length=3)
        ax.text(.03,.97,label+"  "+("A" if j==0 else "B"),transform=ax.transAxes,
                va="top",ha="left",bbox=dict(fc="white",ec="none",pad=1.6))
        if j==0:
            ax.set_ylabel(r"$y\ (h^{-1}\,\mathrm{Mpc})$")
        if i==1:
            ax.set_xlabel(r"$x\ (h^{-1}\,\mathrm{Mpc})$")
        stats[b+str(j)] = dict(mean=mean,scale=unit,rms=float(plane.std()*unit),
                              saturated=float((np.abs(maps[-1])>limit).mean()))
    stats[b+"_correlation"] = np.corrcoef(*maps)[0,1]
    pos = axes[i,1].get_position()
    bar = fig.colorbar(im,cax=fig.add_axes([pos.x1+.014,pos.y0+.035,.019,pos.height-.07]),
                       ticks=np.linspace(-limit,limit,5))
    bar.ax.set_title(r"$10^{-4}$" if i==0 else r"$10^{-2}$",fontsize=10,pad=5)
fig.savefig("gas_draw.pdf",bbox_inches="tight",pad_inches=.05)
fig.savefig("gas_draw.png",dpi=165,bbox_inches="tight",pad_inches=.05)
print(json.dumps(stats,indent=2,allow_nan=False))
