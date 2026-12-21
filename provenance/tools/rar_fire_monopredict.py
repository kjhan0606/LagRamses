"""Fix the dark amplitude from exterior gravity and withhold the gas and stellar velocities."""
import sys
sys.path.insert(0,".")
from common import (hosts,grids,target,radii,nodes,angles,fields,read,write,obs,response,frame,
                    unit,shells,stellar,sphere,np)
import matplotlib.pyplot as plt

trials,views = [],[]
for host in target:
    with np.load(host+".npz",allow_pickle=False) as f:
        gas = f["gas"]
    normal = frame(gas,10.)
    e = unit(np.cross(normal,np.eye(3)[np.argmin(abs(normal))]))
    for angle in angles:
        for beam in (1,2):
            ref = [t for t in obs if t["host"]==host and int(t["angle"])==angle and int(t["beam"])==beam]
            assert len(ref)==6
            if not all(int(t["valid"]) and int(t["regular"]) for t in ref):
                continue
            np.testing.assert_array_equal(radii,[float(t["r"]) for t in ref])
            A,vg,_,_ = response(gas,normal,e,angle,beam)
            raw = np.array([float(t["gas"]) for t in ref])
            assert min(max(abs(vg-raw)),max(abs(vg+raw)))<1.e-7
            for n in grids:
                b,d,q = fields[host,n]
                sb = stellar(host,angle,n,"bar",host)
                sd = stellar(host,angle,n,"total",host)
                sq = stellar(host,angle,n,"Q",host)
                kin = stellar(host,angle,n,"kinetic",host)
                a,dm,excess = sphere[host,n]
                for mode,force,gas_goal,star_goal in (
                        ("native",dm,A@np.sqrt(b+d),np.sqrt(sb+sd)),
                        ("Q",excess,A@np.sqrt(q),np.sqrt(sb+sq)),
                        ("motions",dm,raw,np.sqrt(kin))):
                    if n==512 and mode!="motions":
                        key = "total" if mode=="native" else "Q"
                        np.testing.assert_allclose(gas_goal,[float(t[key]) for t in ref],atol=1.e-7,rtol=0)
                    for i,r in enumerate(shells):
                        info = dict(host=host,n=n,beam=beam,angle=angle,mode=mode,r=r)
                        pieces = []
                        for h in hosts:
                            if host==h:
                                continue
                            k = force[i]/sphere[h,n][1][i]
                            assert abs((a[i]+k*sphere[h,n][1][i])/(a[i]+force[i])-1)<1.e-12
                            v2 = b+k*fields[h,n][1]
                            st2 = sb+k*stellar(host,angle,n,"transfer",h)
                            admissible = min(v2)>=0 and min(st2)>=0
                            item = dict(**info,donor=h,scale=k,valid=int(admissible),gas=None,stars=None,both=None)
                            if admissible:
                                gv = A@np.sqrt(v2)
                                sv = np.sqrt(st2)
                                gerr = max(abs(gv-gas_goal))
                                serr = max(abs(sv-star_goal))
                                item.update(gas=gerr,stars=serr,both=max(gerr,serr))
                                pieces.append((gv,sv,item))
                            trials.append(item)
                        assert pieces
                        g,s,z = zip(*pieces)
                        gm,sm = np.median(g,axis=0),np.median(s,axis=0)
                        med = max(max(abs(gm-gas_goal)),max(abs(sm-star_goal)))
                        # The envelope is descriptive. Selecting its best member uses inner information.
                        errors = sorted(t["both"] for t in z)
                        views.append(dict(**info,valid=len(z),best=min(errors),worst=max(errors),
                                          median_error=np.median(errors),prediction=med,within2=sum(x<=2 for x in errors),
                                          gas_error=max(abs(gm-gas_goal)),star_error=max(abs(sm-star_goal))))
assert len(views)==18*3*3*3 and len(trials)==7*len(views)
write("forecasts",trials)
write("views",views)

report = []
for host,beam in (("m11b",1),("m11b",2),("m11c",2),("m11h",2)):
    for mode in ("Q","native","motions"):
        for r in shells:
            f = [x for x in views if (x["host"],x["beam"],x["mode"],x["r"])==(host,beam,mode,r)]
            fine = {x["angle"]:x for x in f if x["n"]==512}
            assert len(fine)==(8 if host=="m11b" else 1)
            tag = dict(host=host,beam=beam,mode=mode,r=r,views=len(fine),
                       within2=sum(x["within2"]>0 for x in fine.values()),
                       invalid=sum(7-x["valid"] for x in f))
            for key in ("best","prediction","median_error","worst","gas_error","star_error"):
                tag[key] = np.median([x[key] for x in fine.values()])
                tag[key+"_grid"] = max(abs(x[key]-fine[x["angle"]][key]) for x in f)
            report.append(tag)
write("report",report)

plt.rcParams.update({"font.size":10,"pdf.fonttype":42,"xtick.direction":"in","ytick.direction":"in"})
fig,axes = plt.subplots(1,3,figsize=(9.8,4.3),sharey=True,gridspec_kw={"wspace":0})
cap = max(t["prediction"] for t in report)
for ax,mode,title in zip(axes,("Q","native","motions"),("Static QUMOND","Native gravity","Simulated motions")):
    for j,(host,beam) in enumerate((("m11b",1),("m11b",2),("m11c",2),("m11h",2))):
        sel = [t for t in report if (t["host"],t["beam"],t["mode"])==(host,beam,mode)]
        for shift,t,color,marker in zip((.20,0.,-.20),sel,("#135982","#bc4b15","#437541"),("o","s","^")):
            y = 3-j+shift
            ax.plot(t["prediction"],y,marker,color=color,ms=5,label=f'{t["r"]}' if j==0 else None)
    ax.text(.045,.95,title,transform=ax.transAxes,va="top")
    ax.legend(loc="upper left",bbox_to_anchor=(.015,.87),ncol=3,frameon=False,
              columnspacing=.8,handlelength=.7,handletextpad=.35,title="Constraint radius (kpc)")
    ax.set_xlim(0,cap*1.11)
    ax.set_ylim(-.5,5.)
    ax.tick_params(top=True,right=True)
    ax.set_yticks(range(4),["m11h, 2 kpc","m11c, 2 kpc","m11b, 2 kpc","m11b, 1 kpc"])
    ax.xaxis.set_major_locator(plt.MaxNLocator(5,prune="both"))
    for y in (.5,1.5,2.5):
        ax.axhline(y,color=".85",lw=.6)
fig.subplots_adjust(left=.14,right=.99,bottom=.14,top=.98)
fig.supxlabel("Maximum error of the median velocity prediction (km/s)",fontsize=10,y=.024)
for ext in ("pdf","png"):
    fig.savefig("forecast."+ext,dpi=155)
print("EXTERIOR_FORECAST_VERIFIED")
