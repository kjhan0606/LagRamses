"""Plot intrinsic speeds and recovery of the gas contrast after the three short runs."""
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

C = {"weak":"#007365","strong":"#ac481c","halo":"#3b4c78"}
STYLES = {"weak":("o","-"),"strong":("s","--"),"halo":("^",":")}
LEGEND = {"weak":r"QUMOND, $0.003\,a_0$","strong":r"QUMOND, $0.03\,a_0$","halo":"Newtonian + NFW"}


def table(file):
    with open(file) as f:
        return list(csv.DictReader(f))


def column(data,k):
    return np.array([float(row[k]) for row in data])


def draw():
    plt.rcParams.update({"font.size":10,"axes.labelsize":10,"legend.fontsize":10,
                         "axes.spines.top":True,"axes.spines.right":True,"pdf.fonttype":42})
    f,grid = plt.subplots(2,2,figsize=(9,7.2))
    left,right = grid[0]
    impulse,recovery = grid[1]
    for ax,title in zip(grid.ravel(),("Speed from gravity","Gas rotation",
                                      "Gas response, strong − weak","Recovered change in D")):
        ax.grid(axis="y",color=".92",linewidth=.7)
        ax.set_axisbelow(True)
        ax.tick_params(direction="in",top=True,right=True)
        ax.text(.045,.95,title,transform=ax.transAxes,va="top")
    for ax in (left,right,impulse):
        ax.set_xlim(2.05,6.16)
        ax.set_xticks([2.5,3.5,4.5,5.5])
    for ax in (left,right):
        ax.set_ylim(18.,58.)
        ax.set_yticks([20,25,30,35,40,45,50])
        ax.set_xlabel("Radius (kpc)")
    right.tick_params(labelleft=False)
    left.set_ylabel(r"Speed (km s$^{-1}$)")
    impulse.set_xlabel("Radius (kpc)")

    right.tick_params(labelbottom=True)
    for m in C:
        rows = table(Path(m,"final.csv"))
        r = column(rows,"radius_kpc")
        v = np.sqrt(column(rows,"gravity")*r*3.0856775814913673e19)/1.e3
        rot = column(rows,"vphi_kms")
        assert min(v.min(),rot.min())>18 and max(v.max(),rot.max())<50
        marker,ls = STYLES[m]
        for ax,y in ((left,v),(right,rot)):
            ax.plot(r,y,color=C[m],ls=ls,marker=marker,lw=1.65,ms=4.7,
                    mfc="white" if m!="weak" else C[m],label=LEGEND[m])
    right.legend(loc="lower right",frameon=False,handlelength=2,borderaxespad=.8)
    radial = [row for row in table("response.csv") if row["branch"]=="strong"]
    np.testing.assert_allclose(column(radial,"radius_kpc"),r,rtol=1.e-11)
    impulse.axhline(0,color=".4",lw=.85)
    vr,vt = [column(radial,k+"_raw_kms") for k in ("R","phi")]
    impulse.plot(r,vr,"o-",color="#006f92",ms=4,label="Radial")
    impulse.plot(r,vt,"s--",color="#864996",ms=4,label="Azimuthal")
    lo,hi = min(vr.min(),vt.min(),0.),max(vr.max(),vt.max(),0.)
    span = hi-lo
    impulse.set_ylim(lo-.16*span,hi+.53*span)
    impulse.legend(loc="upper left",bbox_to_anchor=(.015,.89),ncol=2,frameon=False)
    impulse.set_ylabel(r"$\Delta v$ (km s$^{-1}$)")
    rows = table("recovery.csv")
    actual = json.loads(Path("delta.json").read_text())["final"]["rotation"]
    np.testing.assert_allclose(column(rows,"truth_dex"),actual,atol=1.e-12)
    recovered = column(rows,"fit_dex")
    low = min(recovered.min(),actual)*1000.
    high = max(recovered.max(),actual)*1000.
    span = high-low
    recovery.axhline(actual*1000,color=".22",ls=":",lw=1.5,label="Intrinsic")
    for inc,c,mark in ((40,"#007365","o"),(60,"#ac481c","s"),(75,"#3b4c78","^")):
        sub = [a for a in rows if int(a["inclination"])==inc]
        recovery.plot(column(sub,"fwhm_kpc"),column(sub,"fit_dex")*1000,
                      color=c,marker=mark,ms=4,lw=1.3,label=f"{inc}°")
    recovery.set_ylim(low-.18*span,high+.54*span)
    recovery.set_xlim(-.12,1.12)
    recovery.set_xticks([0,.5,1.])
    recovery.yaxis.set_label_position("right")
    recovery.tick_params(labelleft=False,labelright=True)
    recovery.set_ylabel(r"$D_{\rm strong}-D_{\rm weak}$ ($10^{-3}$ dex)")
    recovery.set_xlabel("Beam FWHM (kpc)")
    recovery.legend(loc="upper left",bbox_to_anchor=(.02,.89),ncol=4,frameon=False,
                    handlelength=1.2,columnspacing=.8,handletextpad=.3)
    f.subplots_adjust(left=.085,right=.92,bottom=.085,top=.987,wspace=0,hspace=.24)
    for ext in ("png","pdf"):
        f.savefig("disc."+ext,dpi=160)


if __name__=="__main__":
    draw()
