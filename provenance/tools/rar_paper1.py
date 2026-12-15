"""Reproduce the Paper I headline measurements without fitting new data."""
from pathlib import Path
import csv
import json
import hashlib
import numpy as np
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt

ROOT = Path(__file__).resolve().parents[1]/"results"


def table(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def fraction(folder, size):
    rows = table(ROOT/folder/"same_halo.csv")
    if len(rows)!=size:
        raise ValueError(folder)
    shares = {}
    for cov in ("diagonal", "exponential_1kpc"):
        keep = [row for row in rows if row["covariance"]==cov and float(row["tolerance_dex"])==.05]
        pairs = np.array([[float(r[k]) for k in ("sampled_max_bend_share","upper_bend_share")] for r in keep])
        if len(keep)!=(2 if size==8 else 16) or not np.all((pairs[:,0]>0)&
                (pairs[:,0]<=pairs[:,1])&(pairs[:,1]<=1)):
            raise ValueError("Unresolved bend fraction")
        upper = pairs[:,1].max()
        shares[cov] = dict(rows=len(keep), sampled_max=pairs[:,0].max(),upper=upper,
                           sigma_ratio_max=np.sqrt(upper), precision_factor_min=1/np.sqrt(upper))
    return shares


def comparison():
    pred=ROOT/"ddo52_fixed_field_1657967"
    score=json.loads((ROOT/"ddo52_score_1662465/score.json").read_text())
    raw=(pred/"frozen_prediction.json").read_bytes()
    if hashlib.sha256(raw).hexdigest()!=score["frozen_sha256"]:
        raise ValueError("Prediction changed")
    frozen=json.loads(raw)
    radii=np.array([36,72,108])
    np.testing.assert_array_equal(frozen["primary_arcsec"],radii)
    x=np.log10(radii)
    w=np.array([x[1]-x[2],x[2]-x[0],x[0]-x[1]])/(x[2]-x[0])
    np.testing.assert_allclose([w@x,w.sum()],[0,0],atol=1.e-14)
    def bend(v):
        if not np.all(np.isfinite(v)&(v>0)):
            raise ValueError("Bad circular speed")
        return float(w@np.log10(v*v/radii))
    def pick(rows,field):
        use=sorted([r for r in rows if float(r[field]) in radii],key=lambda r:float(r[field]))
        np.testing.assert_array_equal([float(r[field]) for r in use],radii)
        return use
    out={}
    for name,model in (("QUMOND","qumond"),("NFW","nfw_plus_baryons")):
        rows=pick([r for r in table(pred/"predicted_rings.csv") if r["weighting"]=="natural"
                   and r["model"]==model],"angle_arcsec")
        out[name]=bend(np.array([float(r["force_equivalent_km_s"]) for r in rows]))
        np.testing.assert_allclose(out[name],score["primary"]["qumond_dex" if name=="QUMOND" else "halo_dex"],
                                   atol=1.e-12,rtol=0)
    ref=ROOT/"ddo52_hi_refit_1746289/products"
    rows=pick(table(ref/"comparison.csv"),"radius_arcsec")
    def arr(k):
        return np.array([float(r[k+"_km_s"]) for r in rows])
    v=arr("vcirc_published")
    e=arr("vcirc_published_sigma")
    refit=np.hypot(arr("vrot_refit"),arr("vadrift_published"))
    np.testing.assert_array_equal(v,score["circular_speed_km_s"])
    np.testing.assert_array_equal(e,score["marginal_error_km_s"])
    np.testing.assert_allclose(refit,arr("vcirc_using_published_drift"),rtol=1.e-14,atol=0)
    out.update(published=bend(v),refit=bend(refit),sigma=np.linalg.norm(2*w*e/v)/np.log(10),
               box=[bend(v+i*np.sign(w)*e) for i in (-1,1)])
    obs=score["observation"]
    np.testing.assert_allclose(out["box"],obs["ringwise_box_dex"],rtol=0,atol=1.e-13)
    np.testing.assert_allclose([out["sigma"],out["published"],out["refit"]],
        [obs["diagonal_sigma_dex"],obs["contrast_dex"],json.loads((ref/"comparison.json").read_text())[
            "primary_curvature_dex"]["vcirc_using_published_drift_km_s"]],rtol=0,atol=1.e-13)
    out.update(midpoint=(out["QUMOND"]+out["NFW"])/2,model_gap=out["NFW"]-out["QUMOND"],
               shift=out["refit"]-out["published"])
    if not out["box"][0]<out["QUMOND"]<out["published"]<out["midpoint"]<out["NFW"]<out["refit"]<out["box"][1]:
        raise ValueError("Check ordering")
    return out


def draw(data):
    plt.rcParams.update({"font.size":11,"axes.labelsize":11,"pdf.fonttype":42,
                         "font.family":"DejaVu Serif","mathtext.fontset":"dejavuserif"})
    fig, ax=plt.subplots(figsize=(6.25,2.65))
    fig.subplots_adjust(left=.29,right=.97,bottom=.25,top=.96)
    ax.set_xlim(-.157,.126)
    ax.set_ylim(-.6,4.02)
    ax.set_xticks([-.15,-.1,-.05,0,.05,.1])
    ax.set_yticks([3,2,1,0],["QUMOND","Baryons + NFW","Published","Fixed angles"])
    ax.tick_params(axis="y",length=0,pad=7)
    ax.axvline(data["midpoint"],ls="--",color="#56616a",lw=1.1)
    ax.text(data["midpoint"]+.005,3.48,"Midpoint",va="center",ha="left")
    ax.axhline(1.5,color=".83",lw=.8)
    for y,key,color,mark in ((3,"QUMOND","#006882","D"),(2,"NFW","#ad5119","s"),
                             (1,"published","#212b35","o"),(0,"refit","#212b35","o")):
        ax.errorbar(data[key],y,xerr=data["sigma"] if y==1 else None,fmt=mark,ms=7,
                    capsize=4,color=color,mfc="white" if y==0 else color,mew=1.4)
    ax.set_xlabel(r"DDO 52 bend $C$ (dex)")
    fig.savefig("ddo52_ranking.pdf",metadata={"CreationDate":None,"ModDate":None})
    plt.close(fig)


if __name__=="__main__":
    out={"NGC7793":fraction("ngc7793_bend_data_1749720",8),
         "DDO154":fraction("ddo154_force_grid_1749719",32),"DDO52":comparison()}
    draw(out["DDO52"])
    Path("paper1.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
