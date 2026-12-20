"""Compare fixed-comoving-shell contraction and the isolated gravity response."""
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import NullLocator
import numpy as np

plt.rcParams.update({"font.size":10,"axes.labelsize":10,"legend.fontsize":10,
                     "axes.linewidth":.75,"pdf.fonttype":42,"xtick.direction":"in","ytick.direction":"in"})
fig, ax = plt.subplots(3,2,figsize=(7.65,6.6),sharex=True,sharey="row",
                       gridspec_kw={"wspace":0,"hspace":0})
fig.subplots_adjust(left=.146,right=.975,top=.98,bottom=.105)
out = {}
for col,site in enumerate(("l_PP","q_PP")):
    data = json.loads(Path(site+".json").read_text())
    assert data["site"]==site and data["step"]==8
    rows = data["rows"]
    def series(m,field="contraction",mode="volume",order=16):
        selected = [r for r in rows if r["order"]==order and not any(r["shift"])]
        assert [r["radius_cells"] for r in selected]==[4,8,16,32]
        return np.array([r["fields"][m][mode][field] for r in selected])
    x = np.array([r["inner_ckpc_h"] for r in rows if r["order"]==16 and not any(r["shift"])])
    np.testing.assert_allclose(x,[24.4140625,48.828125,97.65625,195.3125])
    delta = series("q_minus_n")
    np.testing.assert_allclose(delta,series("q")-series("n"),atol=1.e-14,rtol=0)
    assert min(delta)>0
    change = 1.e4*(delta/delta[0]-1)
    shift = []
    for r in rows:
        if not any(r["shift"]):
            continue
        i = list(x).index(r["inner_ckpc_h"])
        shift.append(abs(r["fields"]["q_minus_n"]["volume"]["contraction"]/delta[i]-1))
    assert len(shift)==18
    out[site] = dict(r_ckpc_h=x.tolist(),q_minus_n=delta.tolist(),
                     relative_to_n_pct=(100*delta/series("n")).tolist(),
                     max_span_pct=100*(delta.max()-delta.min())/delta[0],
                     max_mass_shift_pct=100*max(abs(series("q_minus_n",mode="mass")/delta-1)),
                     max_order_shift_pct=100*max(abs(series("q_minus_n",order=8)/delta-1)),
                     max_centre_shift_pct=100*max(shift),
                     lcdm=series("l").tolist(),lcdm_ic=series("l_ic").tolist(),
                     q=series("q").tolist(),n=series("n").tolist(),
                     residual_to_total_rms=(series("q_minus_n","residual_ms")/
                         series("q_minus_n","rms_ms")).tolist())
    for axis in ax[:,col]:
        axis.set_xscale("log",base=2)
        axis.set_xticks(x,labels=["24.4","48.8","97.7","195.3"])
        axis.set_xlim(20.3,238)
        axis.xaxis.set_minor_locator(NullLocator())
        axis.grid(axis="y",color="#e3e7ec",lw=.6)
        axis.tick_params(right=True,top=True,pad=4)
    a,b,c=ax[:,col]
    a.axhline(0,color="#627180",lw=.8)
    a.plot(x,series("l_ic"),"o--",label=r"$\Lambda$CDM, $z=99$",color="#7a8590",mfc="white",ms=7,lw=1.3)
    a.plot(x,series("l"),"s-",label=r"$\Lambda$CDM, $z=98.25$",color="#414e86",ms=4,lw=1.3)
    a.set_ylim(-5,22)
    a.set_yticks([0,5,10,15])
    title = (r"$\Lambda$CDM peak", "QUMOND peak")[col]
    a.text(.045,.93,title,ha="left",va="top",transform=a.transAxes)
    if col:
        a.legend(loc="upper right",frameon=False,handlelength=1.6,borderaxespad=.45,labelspacing=.28)
    b.plot(x,series("q"),"o-",color="#087766",label="QUMOND",ms=4)
    b.plot(x,series("n"),"^--",color="#b45320",label="Newtonian baryons",ms=5)
    b.set_ylim(.029,.064)
    b.set_yticks([.035,.045,.055])
    if col:
        b.legend(loc="upper right",frameon=False,handlelength=1.6,borderaxespad=.55,labelspacing=.32)
    c.axhline(0,color="#627180",lw=.8)
    c.plot(x,change,"o-",color="#664284",ms=4)
    c.set_ylim(-4.85,1.)
    c.set_yticks([-4,-3,-2,-1,0])
    c.text(.05,.12,r"$\Delta C_1=$"+f"{delta[0]:.6f}",transform=c.transAxes)
ax[0,0].set_ylabel(r"$C$  [km s$^{-1}$ / (cMpc/$h$)]")
ax[1,0].set_ylabel(r"$C$  [km s$^{-1}$ / (cMpc/$h$)]")
ax[2,0].set_ylabel(r"$10^4\,(\Delta C/\Delta C_1 - 1)$")
fig.text(.56,.021,r"Inner shell radius $R$  [comoving kpc/$h$]",ha="center")
fig.savefig("contraction.pdf")
fig.savefig("contraction.png",dpi=165)
print(json.dumps(out,indent=2,allow_nan=False))
