"""Show the response of the same peaks to added long waves at redshift 99."""
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

data=json.loads(Path("summary.json").read_text())
rows=data["combined"]
assert [x['upper_mpc_h'] for x in rows]==[200,400,800,1600]
assert len(data["cases"])==8
plt.rcParams.update({"font.size":11,"axes.labelsize":11,"legend.fontsize":11,
                     "axes.spines.top":False,"axes.spines.right":False,"pdf.fonttype":42})
fig,(a,b)=plt.subplots(1,2,figsize=(10,4.3))
fig.subplots_adjust(left=.09,right=.985,wspace=.29,bottom=.18,top=.97)
blue,red,grey="#00687b","#b44318","#505768"
for ax in (a,b):
    ax.tick_params(direction="in")
    ax.set_axisbelow(True)
    ax.grid(axis="y",color="#e1e5ea",lw=.7)
    ax.set_xlabel(r"Longest wavelength ($h^{-1}$ Mpc)")
    ax.set_xticks(range(5),["100","200","400","800","1600"])
    ax.set_xlim(-.2,4.2)
x=np.arange(5)
samples=np.array([[1.]*8]+[v["seed_increment_ratios"] for v in rows])
pooled=np.array([1.]+[v["increment_rms_over_short"] for v in rows])
assert min(samples.ravel())>0
a.set_yscale("log")
a.plot(x,samples,color="#a5cdd3",lw=1,alpha=.95)
a.plot(x,pooled,color=blue,marker="o",lw=2)
a.set_ylabel("RMS response / isolated RMS")
a.set_ylim(samples.min()*.80,samples.max()*3.5)
a.text(.04,.955,"QUMOND response to short modes",transform=a.transAxes,va="top")
a.text(.04,.87,"Eight draws and pooled RMS",transform=a.transAxes,va="top",color=blue)
b.set_xticks(range(1,5),["200","400","800","1600"])
b.set_xlim(.8,4.2)
b.set_ylabel("Relative change in force")
vals=[]
for name,label,col,marker in [('q_total','QUMOND',blue,'o'),('newton_total','Newtonian gas',grey,'s'),
                               ('lcdm',r'$\Lambda$CDM',red,'^')]:
    y=np.array([v[name]['relative_l2'] for v in rows])
    vals.extend(y)
    b.semilogy(x[1:],y,lw=1.8,marker=marker,mfc="white",mew=1.6,color=col,label=label)
assert min(vals)>0
b.set_ylim(min(vals)*.65,max(vals)*(max(vals)/min(vals))**.58)
b.text(.04,.955,"Change from the previous cutoff",transform=b.transAxes,va="top")
b.legend(loc='upper left',bbox_to_anchor=(.01,.88),frameon=False,ncol=2,handlelength=1.35,
         handletextpad=.45,columnspacing=.95)
for ext in ('png','pdf'):
    fig.savefig('response.'+ext,dpi=150)
