"""Check for centrally enhanced gas relative to concentric shells in both parents."""
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from g434_matched_density import grafic_density, snapshot_density
from peak_reference_aperture_evolution import average, main, stencil


def save(filename, records):
    with open(filename, "x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(records[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


def plot(diagnostics):
    fig, axes = plt.subplots(2, 1, figsize=(6.2, 5.9), sharex=True, gridspec_kw={"hspace": 0})
    for ax, model, title in zip(axes, ("l","q"), (r"$\Lambda$CDM", "QUMOND"), strict=True):
        for site, color, marker in (("l_PP","#135b89","o"), ("q_PP","#bc4d24","s")):
            # Disjoint shells. Position markers at radial midpoints.
            data = [r for r in diagnostics if r["site"]==site and r["model"]==model]
            y = [data[0]["inside_end"]]+[r["shell_end"] for r in data]
            edges = np.array([0,2,4,6,8])*100/256
            label = "Current zoom centre" if site=="l_PP" else "Second pilot centre"
            ax.stairs(np.array(y)*100,edges,baseline=None,color=color,lw=1.6)
            ax.plot((edges[1:]+edges[:-1])/2,np.array(y)*100,marker,color=color,ms=5,label=label)
        ax.tick_params(which="both",direction="in",top=True,right=True)
        ax.set_ylabel(r"$100\,\delta_{\rm gas}$")
        ax.set_xlim(0,3.125)
        ax.text(.035,.88,title,transform=ax.transAxes,fontsize=10)
    axes[0].set_ylim(-2,17)
    axes[0].set_yticks(np.arange(0,16,3))
    axes[0].legend(loc="upper right",fontsize=10,frameon=False)
    axes[1].set_ylim(.425,.575)
    axes[1].set_yticks(np.arange(.44,.57,.02))
    axes[1].text(.965,.09,r"$z=48.98$",ha="right",transform=axes[1].transAxes,fontsize=10)
    axes[1].set_xlabel(r"Comoving radius ($h^{-1}\,{\rm Mpc}$)")
    fig.subplots_adjust(left=.15,right=.965,bottom=.11,top=.98)
    fig.savefig("profiles.pdf")
    fig.savefig("profiles.png",dpi=140)


def replot():
    with open("pilots.csv") as stream:
        rows = list(csv.DictReader(stream))
    for row in rows:
        for key in ("inside_end", "shell_end"):
            row[key] = float(row[key])
    plot(rows)


def measure():
    samples, pilot, data = main()
    offsets = {r: stencil(r) for r in (2,4,6,8)}
    diagnostics, populations, signals = [], [], {}
    for model in ("q","l"):
        root = Path(model)
        first, _ = grafic_density(root/"ic8/ic_deltab")
        last, _ = snapshot_density(root/"output_00001/data_00001.h5")
        for outer in (4,6,8):
            inner = outer-2
            # Compare the fixed inner 33 cells to each disjoint shell.
            shell = offsets[outer][(offsets[outer]**2).sum(axis=1)>inner**2]
            assert len(shell)==len(offsets[outer])-len(offsets[inner])
            np.testing.assert_array_equal(shell.sum(axis=0),[0,0,0])
            for tag in ("random","q","l"):
                def pair(r):
                    change, end, _ = data[tag,r,model]
                    return np.column_stack((end-change,end))
                core = pair(2)
                mean = (len(offsets[outer])*pair(outer)-len(offsets[inner])*pair(inner))/len(shell)
                points = samples[tag]
                # Direct check at all selected centres plus a systematic subset.
                indices = np.unique([*range(0,len(points),64),*[int(p["source_index"]) for p in pilot
                                                               if p["sample_signs"].startswith(tag+"_")]])
                direct = average((first,last),points[indices],shell)
                np.testing.assert_allclose(mean[indices],direct,atol=1.e-14,rtol=1.e-12)
                x = core-mean
                delta = x[:,1]-x[:,0]
                assert np.isfinite(x).all() and np.isfinite(delta).all()
                signals[tag,outer,model] = (x[:,1],delta)
                rand_end, rand_change = signals["random",outer,model]
                for site in pilot:
                    if not site["sample_signs"].startswith(tag+"_"):
                        continue
                    j = int(site["source_index"])
                    diagnostics.append(dict(site=site["sample_signs"], model=model,
                        min_cells=inner, max_cells=outer, inside_end=core[j,1], shell_end=mean[j,1],
                        contrast_start=x[j,0],contrast_end=x[j,1], growth=delta[j],
                        end_fraction_le_random=np.mean(rand_end<=x[j,1]),
                        growth_fraction_le_random=np.mean(rand_change<=delta[j])))
        del first,last
    for tag in ("random","q","l"):
        counts = []
        for outer in (4,6,8):
            q,dq = signals[tag,outer,"q"]
            l,dl = signals[tag,outer,"l"]
            common = (q>0)&(l>0)&(dq>0)&(dl>0)
            counts.append(common)
            populations.append(dict(sample=tag,outer_cells=outer,sites=len(q),joint_positive=int(((q>0)&(l>0)).sum()),
                joint_positive_growing=int(common.sum()),joint_all_shells_so_far=int(np.logical_and.reduce(counts).sum()),
                corr_end=np.corrcoef(q,l)[0,1],corr_change=np.corrcoef(dq,dl)[0,1],
                rms_q=np.sqrt(np.mean(q*q)),rms_l=np.sqrt(np.mean(l*l))))
    assert len(diagnostics)==36 and len(populations)==9
    save("pilots.csv",diagnostics)
    save("shells.csv",populations)
    plot(diagnostics)


if __name__ == "__main__":
    import sys
    if sys.argv[1:] == ["--replot"]:
        replot()
    elif not sys.argv[1:]:
        measure()
    else:
        raise SystemExit("Expected no arguments or --replot")
