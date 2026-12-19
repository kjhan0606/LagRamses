"""Controlled circular projection of the two NGC 2403 AMR layouts."""
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from peak_fr02_cross_read import sample, n, angles, r, weights, sigma

# For known centre, inclination and systemic velocity, the equal-error
# least-squares amplitude of cos(phi-PA) divided by sin(i) is a weighted
# mean of the intrinsic speed, with weights cos(phi-PA)^2. Rotate the
# in-plane axis and, for the wedge, its angular mask together.
def ring_fit(v, mode, m):
    angle = 2*np.pi*np.arange(m)/m
    speed = v[:,:,::n//m]
    assert n%m==0 and speed.shape == (2,3,m)
    if mode == "pair":
        return .5*(speed[:,:,:m//2]+speed[:,:,m//2:])
    window = np.cos(angle)**2
    if mode=="wedge":
        # Two 45-degree sectors about the projected major axis.
        j = np.arange(m)%(m//2)
        dist = np.minimum(j, m//2-j)
        window[dist>m//16] = 0
        window[dist==m//16] *= .5
    else:
        assert mode=="ring"
    fit = np.fft.irfft(np.fft.rfft(speed)*np.fft.rfft(window).conj(),n=m)/window.sum()
    np.testing.assert_allclose(fit[:,:,:m//2],fit[:,:,m//2:],rtol=1e-12)
    for i in (0,m//16,137%m):
        w = np.roll(window,i)
        # Direct projection and fit for a nonzero inclination.
        design = np.sin(np.deg2rad(60))*np.cos(angle-angle[i])
        mask = np.divide(w,design**2,out=np.zeros_like(w),where=abs(design)>1e-12)
        los = speed*design
        direct = (los*design*mask).sum(axis=2)/(design**2*mask).sum()
        np.testing.assert_allclose(direct, fit[:,:,i], rtol=1e-12)
    return fit[:,:,:m//2]


def delta(fit):
    return 2*weights @ np.log10(fit[0]/fit[1])


def models(path, level, cut, halo):
    b,q = sample(path,level,cut).transpose(2,0,1)
    return np.sqrt(np.array([q,b+halo[:,None]]))


out = []
profiles = {}
check = dict(np.load("angles.npz",allow_pickle=False))
for folder in sorted(Path(".").glob("wide_*")):
    _,ml,lev = folder.name.split("_")
    orig = json.loads((folder/"measurement.json").read_text())
    b,_,h = np.array(orig["uniform_kms"])
    halo = h**2-b**2
    wide = models(folder/"plane.txt",int(lev),False,halo)
    cut = models(Path(f"cross_{ml}_{lev}/plane.txt"),int(lev),True,halo)
    for mode in ("pair","wedge","ring"):
        ref = ring_fit(wide,mode,n)
        target = ring_fit(cut,mode,n)
        a,b = delta(ref),delta(target)
        shift = b-a
        assert np.isfinite(shift).all()
        key = f"ml{ml}_L{lev}_{mode}"
        profiles[key] = np.stack([a,b,shift])
        if mode=="pair":
            # The earlier diagnostic averaged squared speeds on opposite
            # rays. Inversion symmetry should make the two conventions agree.
            np.testing.assert_allclose(profiles[key], check[f"ml{ml}_L{lev}_diameter"],atol=1e-10,rtol=0)
        changes = {}
        for m in (256,512,1024):
            lower = delta(ring_fit(cut,mode,m))-delta(ring_fit(wide,mode,m))
            changes[f"max_error_{m}_dex"] = np.max(abs(shift[::n//m]-lower))
        out.append(dict(ml=ml,pc=orig["dx_pc"],window=mode,
                        wide_min_dex=a.min(),wide_max_dex=a.max(),cross_min_dex=b.min(),cross_max_dex=b.max(),
                        shift_abs_dex=max(abs(shift)),max_change_over_wide=np.max(abs(shift/a)),
                        shift_over_sigma=max(abs(shift))/sigma,flipped_fraction=np.mean(a*b<0),
                        q_speed_change_kms=np.max(abs(target[0]-ref[0])),
                        nfw_speed_change_kms=np.max(abs(target[1]-ref[1])),**changes))
assert len(out)==3*int(Path("count.txt").read_text())
with open("projection.csv","x",newline="") as stream:
    writer=csv.DictWriter(stream,fieldnames=out[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(out)
np.savez_compressed("projection.npz",**profiles)

plt.rcParams.update({"font.size":10,"font.family":"DejaVu Sans","mathtext.fontset":"dejavusans",
                     "axes.linewidth":.75,"pdf.fonttype":42})
fig,axes=plt.subplots(3,2,figsize=(7.2,6.9),sharex=True,sharey="row")
fig.subplots_adjust(left=.112,bottom=.105,right=.985,top=.99,wspace=0,hspace=.095)
phi=np.rad2deg(angles[:n//4+1])
levels=[9,10,11] if len(out)==18 else [9,10]
for i,(mode,label) in enumerate([("pair","Opposite points"),("wedge","Two 45° sectors"),("ring","Full ring")]):
    for j,ml in enumerate(("0.5","0.7")):
        ax=axes[i,j]
        ax.axhline(0,lw=.7,color=".35",zorder=0)
        for lev,color,style in zip(levels,("#A04C21","#145F8D","#00846B"),("-","--","-.")):
            y=profiles[f"ml{ml}_L{lev}_{mode}"][2]
            ax.plot(phi,1000*y[:len(phi)],lw=1.5,color=color,ls=style,label=f"{64000/2**lev:g} pc")
        ax.text(.04,.93,label if i else f"{label},  $\\Upsilon_\\star={ml}$",va="top",transform=ax.transAxes)
        ax.set_xticks([0,15,30,45,60,75,90])
        ax.set_xlim(-3,93)
        ax.tick_params(direction="in",right=True,top=True)
        if j==0:
            ax.set_ylabel(r"$\Delta C$ ($10^{-3}$ dex)")
    lo,hi=axes[i,0].get_ylim()
    axes[i,0].set_ylim(lo-.05*(hi-lo),hi+(.6 if i==0 else .32)*(hi-lo))
    if i==0:
        for ax in axes[i]:
            ax.legend(loc="upper right",bbox_to_anchor=(1,.87),frameon=False,
                      handlelength=1.5,handletextpad=.4,borderpad=.1,labelspacing=.12)
fig.text(.545,.025,"Angle between the major axis and the interface normal (deg)",ha="center")
fig.savefig("crossing.pdf")
fig.savefig("crossing.png",dpi=150)
