"""J124433 mock radial response and paired classification rates."""
import csv
import json
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.ticker import MultipleLocator


def read(name):
    with open(name+".csv") as f:
        return list(csv.DictReader(f))


def main():
    meta=json.loads(Path("design.json").read_text())
    w=np.array(meta["weights"])
    np.testing.assert_allclose(w@np.array(meta["response"]),0.,atol=1.e-12)
    assert meta["test_count"]==754
    data=[r for r in read("separation") if int(r["pressure"])]
    assert len(data)==6
    profile=read("kernel")
    y=np.array([float(r["response"]) for r in profile])
    x=np.array([float(r["radius_lo"]) for r in profile])
    np.testing.assert_allclose(y.sum(),0.,atol=1.e-12)
    np.testing.assert_allclose(np.diff(x),.125)
    col=["#046a72","#a44812"]
    plt.rcParams.update({"font.size":10,"axes.labelsize":10,"axes.linewidth":.7,"pdf.fonttype":42})
    fig,(a,b)=plt.subplots(1,2,figsize=(7.1,3.0),gridspec_kw={"wspace":.39})
    fig.subplots_adjust(left=.115,right=.978,bottom=.184,top=.966)
    a.text(.04,.95,"(a) Radial response",va="top",transform=a.transAxes)
    a.axhline(0,color="0.55",lw=.7)
    a.bar(x,y,align="edge",width=.117,color=np.where(y>0,col[0],col[1]))
    a.set(xlim=(0,4.3),ylim=(-.035,.055),xticks=range(5),xlabel="Radius / beam FWHM",ylabel="Weight per radial bin")
    a.yaxis.set_major_locator(MultipleLocator(.02))
    b.text(.04,.95,"(b) Mock classifications",va="top",transform=b.transAxes)
    b.axhline(50,color="0.45",ls=":",lw=1)
    for i,label in enumerate(("NFW","m11q")):
        subset=[r for r in data if r["halo"]==label]
        assert len({r["field"] for r in subset})==3
        for j,r in enumerate(subset):
            values=[100*float(r[k+"_sky"]) for k in ("full","local")]
            b.plot(np.array([0.,1.])+(i-.5)*.23+(j-1)*.045,values,marker=("o","s")[i],
                   ms=4.5,lw=.9,color=col[i],label=label if not j else None)
    b.set(xlim=(-.3,1.3),ylim=(43,105),xticks=[0,1],xticklabels=["Full profile","Contrast"],ylabel="Correct choice (%)")
    b.legend(loc="upper right",bbox_to_anchor=(.99,.865),handlelength=1.6,frameon=False)
    for ax in (a,b):
        ax.tick_params(direction="in",top=True,right=True)
    for ext in ("pdf","png"):
        fig.savefig("contrast."+ext,dpi=190)
    print("MOCK_FIGURE_VERIFIED")


if __name__=="__main__":
    main()
