"""Compare single-epoch moment maps with the circular injections in the same geometry."""
import csv

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def read(name):
    with open(name+".csv") as f:
        return list(csv.DictReader(f))


def write(name,rows):
    with open(name+".csv","x",newline="") as f:
        w = csv.DictWriter(f,list(rows[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def vals(data,k):
    return np.array([float(t[k]) for t in data])


def rms(v):
    return np.sqrt(np.mean(v*v))


def eligible(row,cut):
    if cut=="all":
        return True
    return bool(int(row["valid"]) and (cut=="valid" or int(row[cut])))


hosts = ("m11b","m11d","m11e","m11i","m11q","m11h")
methods = ("rotation","kinematic","thermal","known_total_blur","known_Q_blur")
samples,slopes = [],[]
for h in hosts:
    views = read(h+"_views")
    rings = read(h+"_profiles")
    assert len(views)==240 and len(rings)==96 and all(t["host"]==h for t in views+rings)
    for beam in (1,2):
        for angle in range(0,360,45):
            stacks = [t for t in rings if int(t["beam"])==beam and int(t["angle"])==angle]
            r = vals(stacks,"r")
            np.testing.assert_array_equal(r,np.arange(7.25,10.,.5))
            x = np.log(r)
            x -= x.mean()
            def beta(y):
                return .5*(np.log(y)@x)/(x@x) if y.min()>0 else ""
            t0 = stacks[0]
            base,kin,th,lt,qt = [vals(stacks,k) for k in ("rotation","kin","thermal_term","total","Q")]
            checks = dict(rotation=base,kinematic=base+kin,thermal=base+kin+th,
                          known_total_blur=base+kin+th-vals(stacks,"smear_total"),
                          known_Q_blur=base+kin+th-vals(stacks,"smear_Q"))
            for method,y in checks.items():
                a = [t for t in views if int(t["beam"])==beam and int(t["angle"])==angle
                     and float(t["width"])==1.5 and t["method"]==method]
                assert len(a)==1
                np.testing.assert_allclose([rms(y-lt),rms(y-qt)],
                                           [float(a[0][k]) for k in ("err_total","err_Q")],rtol=1.e-10)
                slopes.append(dict(host=h,beam=beam,angle=angle,regular=int(eligible(t0,"regular")),
                                   valid=t0["valid"],method=method,beta=beta(y),total=beta(lt),Q=beta(qt)))
        for width in (1.,1.5,2.):
            for cut in ("all","valid","regular","strict","loose"):
                for method in methods:
                    all_views = [t for t in views if int(t["beam"])==beam and t["method"]==method
                                 and float(t["width"])==width]
                    assert sorted(int(t["angle"]) for t in all_views)==list(range(0,360,45))
                    good = [t for t in all_views if eligible(t,cut)]
                    tag = dict(host=h,pilot=int(h=="m11h"),beam=beam,width=width,cut=cut,method=method,views=len(good))
                    samples.append(dict(**tag,relative=np.median(vals(good,"relative")) if good else "",
                                        err_gap=np.median(vals(good,"err_total")/vals(good,"gap")) if good else "",
                                        nearer_total=sum(int(t["nearer_total"]) for t in good),
                                        negative=sum(int(t["negative"])>0 for t in good),
                                        smear_gap=np.median(vals(good,"blur_total")/vals(good,"gap")) if good else ""))
write("sample",samples)
write("slopes",slopes)
subset = [t for t in samples if t["width"]==1.5 and t["cut"] in ("all","regular") and t["views"]
          and t["method"] in ("rotation","thermal")]
write("selected",subset)

# Show all azimuths, including irregular galaxies, separately from the
# narrower selection. Columns share the host axis and the error scale.
plt.rcParams.update({"font.size":10,"legend.fontsize":10,"xtick.direction":"in","pdf.fonttype":42})
fig,axes = plt.subplots(1,2,figsize=(9.3,5.3),sharex=True,sharey=True,gridspec_kw={"wspace":0})
for ax,beam in zip(axes,(1,2)):
    ax.text(.045,.94,f"{beam} kpc beam",transform=ax.transAxes,weight="bold")
    ax.set_yticks(np.arange(6),[*hosts[:-1],"m11h (pilot)"])
    ax.set_ylim(5.55,-2.45)
    ax.set_xscale("log")
    ax.set_xlabel("Relative RMS error")
    ax.tick_params(top=True,axis="x")
    ax.tick_params(axis="y",left=False)
    for j in (0,2,4):
        ax.axhspan(j-.5,j+.5,color="#f1f4f6",lw=0)
    ax.axhline(4.5,color=".68",lw=.7)
    for method,delta,color,sym,label in (("rotation",-.14,"#444444","o","Rotation alone"),
                                        ("thermal",.14,"#0069a8","s","With line widths")):
        for j,h in enumerate(hosts):
            y = j+delta
            z = [t for t in subset if t["beam"]==beam and t["method"]==method and t["host"]==h]
            all_v = next(t for t in z if t["cut"]=="all")
            regular = [t for t in z if t["cut"]=="regular"]
            ax.scatter(all_v["relative"],y,marker=sym,color=color,s=34,label=label if j==0 else None)
            if regular:
                ax.scatter(regular[0]["relative"],y,marker=sym,s=80,facecolor="none",edgecolor=color,lw=1.4)
    ax.legend(loc="upper left",bbox_to_anchor=(.005,.91),ncol=2,frameon=False,
              handletextpad=.25,columnspacing=.5,borderpad=.25)
    ax.text(.045,.759,"Outlines show regular views only.",transform=ax.transAxes)
fig.subplots_adjust(left=.13,right=.985,top=.975,bottom=.12)
fig.savefig("maps.pdf")
fig.savefig("maps.png",dpi=135)
print("FIRE_MAPS_VERIFIED")
