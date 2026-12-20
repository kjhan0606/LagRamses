"""Angular integral of the aperture response to Gaussian waves absent from the 25 Mpc/h box."""
import csv
import json
import math
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import simpson
from scipy.signal import fftconvolve
from scipy.special import ndtr

sys.path.insert(0, str(Path.cwd()))
from dwarf_long import unroll, DX, LABELS
from qumond_parent_spectra import spline


def radial_pairs(cells):
    # The difference of two uniformly sampled octet coordinates has weights 1,2,1.
    xyz = unroll(cells)
    mask = np.zeros(xyz.max(axis=0)+1)
    mask[tuple(xyz.T)] = 1.
    n = len(cells)
    assert mask.sum() == n
    count = fftconvolve(mask,mask[::-1,::-1,::-1], mode="full")
    autocorr = np.rint(count).astype(int)
    assert np.max(abs(count-autocorr)) < 1.e-6 and autocorr.min() == 0
    assert autocorr.sum() == n*n
    pos = np.argwhere(autocorr > 0)
    weights = autocorr[tuple(pos.T)]
    sep = 2*(pos-np.array(mask.shape)+1)
    bins = np.zeros(int(np.sum((abs(sep).max(axis=0)+1)**2))+1)
    for d in np.indices((3,3,3)).reshape(3,-1).T-1:
        r2 = np.sum((sep+d)**2, axis=1)
        bins += np.bincount(r2, weights=weights*2**np.count_nonzero(d==0), minlength=len(bins))
    assert bins[0] == 8*n and bins.sum() == (8*n)**2
    active = np.flatnonzero(bins)
    return DX/2*np.sqrt(active), bins[active]/bins.sum()


def angular_power(k, cells):
    # <|W|^2> over direction is the pair-weighted sinc(kr). Evaluate its
    # Taylor series in scaled separation and check against direct sums.
    r, weights = radial_pairs(cells)
    x = k[-1]*r
    assert x.max()**44 / math.factorial(45) < 1e-13
    coeff = [(-1)**p*(weights @ x**(2*p))/math.factorial(2*p+1) for p in range(22)]
    result = np.polynomial.polynomial.polyval((k/k[-1])**2, coeff)
    test = np.linspace(0,len(k)-1,23,dtype=int)
    direct = np.sinc(k[test,None]*r/np.pi)@weights
    np.testing.assert_allclose(result[test],direct,atol=2e-13,rtol=0)
    assert np.all((result>0)&(result<=1))
    return result


def integrand(k):
    ref = json.loads(Path("ref/normalization.json").read_text())
    fields = []
    for key,vkey in (("q","velocity_factor_km_s_per_Mpc_h"),("l","lcdm_velocity_factor")):
        table = np.loadtxt(Path("ref",key,"transfer_z99.dat"))
        fields.extend([spline(table,2,k),ref[vkey]*spline(table,11,k)])
    matrix = np.stack(fields)
    return (4*np.pi*ref["force_pnorm"]*k**(3+ref["nspec"]))*matrix[:,None]*matrix[None,:]


def measure():
    logk = np.linspace(np.log(2*np.pi/100),np.log(2*np.pi/25),16385)
    k = np.exp(logk)
    spectral = integrand(k)
    previous = json.loads(Path("sensitivity.json").read_text())
    assert previous["field_order"] == list(LABELS)
    with open("measurements.csv") as stream:
        rows = list(csv.DictReader(stream))
    report, records = {}, []
    with np.load("trace/traces.npz") as archive:
        for row in rows:
            tag = "g"+row["group_id"]+"_r"+row["aperture"]
            cells = archive[tag+"_cell_xyz"].astype(int)
            weight = angular_power(k,cells)
            def cov(stride):
                sl = slice(None,None,stride)
                return simpson(spectral[:,:,sl]*weight[sl], x=logk[sl], axis=-1)
            value = cov(1)
            sigma = np.sqrt(np.diag(value))
            scale = np.outer(sigma,sigma)
            err = np.max(abs(cov(2)-value)/scale)
            assert err < 1e-7 and np.linalg.eigvalsh(value/scale).min() > -1e-12
            x = np.array([float(row[key]) for key in LABELS])
            flips = ndtr(-abs(x)/sigma)
            comparisons = {}
            for length,b in previous["bands"].items():
                trial = b["results"].get(tag)
                if trial:
                    comparisons[length] = dict(rms_ratio=(trial["rms"]/sigma).tolist(),
                                               flip_diff=(trial["fraction_reversed"]-flips).tolist())
            report[tag] = dict(correlation=(value/scale).tolist(), quadrature_error=err,
                               lattice_comparison=comparisons)
            item = dict(group_id=row["group_id"],rank=json.loads(row["ranks"])["DDO47_ml2.0"],
                        aperture=int(row["aperture"]), passes=row["passes"],all_above_500=row["all_above_500"])
            for i,label in enumerate(LABELS):
                item[label] = x[i]
                item[label+"_sigma"] = sigma[i]
                item[label+"_flip"] = flips[i]
            records.append(item)
    records.sort(key=lambda r:(r["rank"],r["aperture"]))
    with open("continuum.csv","x") as out:
        writer = csv.DictWriter(out, fieldnames=list(records[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)
    Path("checks.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    return [r for r in records if r["aperture"]==4]


def draw(rows):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import MultipleLocator
    plt.rcParams.update({"font.size":10, "font.family":"DejaVu Sans", "pdf.fonttype":42,
                         "axes.linewidth":.75, "axes.edgecolor":"#414b56"})
    fig, axes = plt.subplots(1,2,figsize=(7.1,4.8),sharey=True,gridspec_kw={"wspace":0})
    fig.subplots_adjust(left=.147,right=.988,top=.98,bottom=.17)
    for j,(key,mult,bounds,step,name) in enumerate([
            ("l_delta",100.,(-.85,3.12),1.,r"$\Lambda$CDM"),
            ("q_delta",1000.,(-1.63,1.63),.5,"Baryons for QUMOND")]):
        ax = axes[j]
        ax.set_xlim(*bounds)
        ax.set_ylim(12.6,-1.05)
        ax.set_yticks(range(1,13), [str(r["group_id"]) for r in rows])
        ax.set_xticks(np.arange(0,3.1,1) if j==0 else [-1.,0.,1.])
        ax.xaxis.set_minor_locator(MultipleLocator(step/2))
        ax.tick_params(axis="y",left=not j,length=2,pad=5)
        ax.text(.5,.954,name,transform=ax.transAxes,ha="center",va="center")
        ax.axvline(0.,ymax=.893,color="#45556a",lw=.8,ls="--")
        for row in rows:
            i = row["rank"]
            selected = row["passes"]=="True"
            color = ("#146761" if row["all_above_500"]=="True" else "#b84f19") if selected else "#64798b"
            if selected:
                ax.axhspan(i-.45,i+.45,color=color,alpha=.075,lw=0)
            ax.errorbar(mult*row[key],i,xerr=mult*row[key+"_sigma"],fmt="o" if selected else "s",
                        markersize=5 if selected else 3.5, color=color,elinewidth=1.45 if selected else .8,
                        capsize=2,markerfacecolor=color if selected else "white")
        ax.set_xlabel(r"Gas density contrast  $10^"+str(j+2)+r"\delta_{\rm b}$")
    axes[0].set_ylabel("Group in mass-rank order")
    fig.text(.55,.025,r"Points show the initial field at $z=99$. Bars show the rms from waves of $25$–$100\,h^{-1}$ Mpc.",
             ha="center",fontsize=9)
    fig.savefig("dwarf_gas.pdf",metadata={"CreationDate":None})
    fig.savefig("dwarf_gas.png",dpi=160)


if __name__ == "__main__":
    draw(measure())
