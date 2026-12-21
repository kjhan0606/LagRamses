"""Certified one-parameter upper and lower bounds for the six speeds and stellar rms."""
import sys
import heapq
import numpy as np
import matplotlib.pyplot as plt
sys.path.insert(0,".")
from previous import (hosts, grids, angles, fields, response, obs, read, write, tensors, target,
                      frame, rms, unit, radii)


def minimize(A,b,d,goal,bar,dh,star,k0):
    # Two optimization problems use the same gas data, with and without the star.
    B = np.r_[b,bar]
    D = np.r_[d,dh]
    assert min(D)>0 and k0>0
    matrix = np.zeros((7,161))
    matrix[:6,:160] = A
    matrix[6,160] = 1
    y = np.r_[goal,star]
    lo = max(0.,np.max(-B/D))

    def at(k):
        return np.sqrt(np.maximum(0,B+D*k))

    def residual(k):
        return matrix@at(k)-y

    # For all larger k, any one gas constraint rules out a better maximum error.
    # |sqrt(b+k*d)-sqrt(k*d)| <= sqrt(|b|).
    ref = max(abs(residual(k0)))
    tail = (matrix@np.sqrt(D))[:6]
    bound = (abs(matrix)@np.sqrt(abs(B)))[:6]
    assert min(tail)>0
    hi = max(k0,lo, np.min(((goal+ref+bound+1.)/tail)**2))
    assert max(np.sqrt(hi)*tail-bound-goal)>ref
    positive = np.maximum(matrix,0)
    negative = np.minimum(matrix,0)

    def solve(n):
        best = max(abs(residual(k0)[:n]))
        scale = k0
        stack = [(0.,lo,hi)]
        iterations = 0
        while stack:
            floor,left,right = heapq.heappop(stack)
            if best-floor<=1.e-6:
                break
            mid = .5*(left+right)
            err = max(abs(residual(mid)[:n]))
            if err<best:
                best,scale = err,mid
            for i,j in ((left,mid),(mid,right)):
                low,high = at(i),at(j)
                lower = positive@low + negative@high - y
                upper = positive@high + negative@low - y
                gap = max(0.,max(lower[:n]),max(-upper[:n]))
                if gap<=best:
                    heapq.heappush(stack,(gap,i,j))
            iterations += 1
            assert iterations<5000
        diff = residual(scale)
        assert abs(max(abs(diff[:n]))-best)<1.e-9
        return scale,best,diff,iterations

    kg,eg,rg,ng = solve(6)
    k,e,r,n = solve(7)
    assert e>=eg-1.01e-6
    return dict(gas_scale=kg,gas_only=eg,gasfit_star=abs(rg[6]),scale=k,joint=e,
                stellar=abs(r[6]),gas=max(abs(r[:6])),iterations=n+ng,
                **{f"res{i}":a for i,a in enumerate(r)})


orders = ("gas","circular","qumond")
old = {(t["host"],int(t["angle"]),int(t["beam"]),int(t["n"]),t["calibration"],t["donor"]):t
       for t in read("oldfits")}
archive = {(t["host"],int(t["angle"]),int(t["beam"]),int(t["n"]),t["calibration"],int(t["aperture"])):t
           for t in read("oldviews")}
trials,best = [],[]
for host in target:
    with np.load(host+".npz",allow_pickle=False) as f:
        gas = f["gas"]
    normal = frame(gas,10.)
    e1 = unit(np.cross(normal,np.eye(3)[np.argmin(abs(normal))]))
    for angle in angles:
        for beam in (1,2):
            prev = [u for u in obs if u["host"]==host and int(u["beam"])==beam and int(u["angle"])==angle]
            if not all(int(u["valid"]) and int(u["regular"]) for u in prev):
                continue
            raw = np.array([float(u["gas"]) for u in prev])
            A,vg,los,l = response(gas,normal,e1,angle,beam)
            assert min(rms(raw-vg),rms(raw+vg))<1.e-7
            for n in grids:
                b,dm,q = fields[host,n]
                for mode,goal in zip(orders,[raw,A@np.sqrt(b+dm),A@np.sqrt(q)]):
                    key = (host,angle,beam,n,mode)
                    for aperture in (10,15,20):
                        t = archive[key+(aperture,)]
                        def moment(kind,name=host):
                            return l@tensors[name,host,n,aperture,kind]@l
                        star = float(t[dict(gas="stellar",circular="native",qumond="Q")[mode]])
                        bar = moment("bar")
                        tag = dict(host=host,angle=angle,beam=beam,n=n,mode=mode,aperture=aperture)
                        pieces = []
                        for donor in hosts:
                            if donor==host:
                                continue
                            fit = old[key+(donor,)]
                            k0 = float(fit["scale"])
                            d = fields[donor,n][1]
                            speed = A@np.sqrt(np.maximum(b+k0*d,0))
                            assert abs(rms(speed-goal)-float(fit["rotation_rms"]))<1.e-7
                            rec = minimize(A,b,d,goal,bar,moment("transfer",donor),star,k0)
                            pieces.append(dict(**tag,donor=donor,**rec))
                        trials.extend(pieces)
                        g = min(pieces,key=lambda u:u["gas_only"])
                        w = min(pieces,key=lambda u:u["joint"])
                        assert g["gas_only"]<=w["joint"]+1.01e-6
                        best.append(dict(**tag,gas_halo=g["donor"],gas=g["gas_only"],
                                         joint_halo=w["donor"],joint=w["joint"],scale=w["scale"],
                                         star=w["stellar"],radial=w["gas"],under1=sum(p["joint"]<=1 for p in pieces),
                                         under2=sum(p["joint"]<=2 for p in pieces)))
    print(host,flush=True)
assert len(best)==486 and len(trials)==3402
write("best",best)
write("trials",trials)

report = []
for name,beam in (("m11b",1),("m11b",2),("m11c",2),("m11h",2)):
    for aperture in (10,15,20):
        for mode in orders:
            f = [t for t in best if t["mode"]==mode and t["host"]==name and t["beam"]==beam and t["aperture"]==aperture]
            base = [t for t in f if t["n"]==512]
            idx = {t["angle"]:t for t in base}
            assert len(base)==(8 if name=="m11b" else 1)
            item = dict(host=name,beam=beam,aperture=aperture,mode=mode,n=len(base),
                        below1=sum(t["under1"]>0 for t in base),below2=sum(t["under2"]>0 for t in base))
            for k in ("gas","joint"):
                values = [x[k] for x in base]
                item[k] = np.median(values)
                item[k+"_min"] = min(values)
                item[k+"_max"] = max(values)
                item[k+"_grid"] = max(abs(t[k]-idx[t["angle"]][k]) for t in f)
            report.append(item)
write("report",report)

plt.rcParams.update({"font.size":10,"pdf.fonttype":42,"xtick.direction":"in","ytick.direction":"in"})
fig,axes = plt.subplots(1,2,figsize=(8.65,4.9),sharey=True,gridspec_kw={"wspace":0})
for ax,mode,title in zip(axes,("qumond","gas"),("QUMOND prediction","Simulated motions")):
    sel = [v for v in best if v["aperture"]==20 and v["n"]==512 and v["mode"]==mode
           and ((v["host"]=="m11b" and v["beam"]==1) or v["host"]!="m11b")]
    for j,x in enumerate(sel):
        y = 9-j
        ax.plot([x["gas"],x["joint"]],[y,y],color=".6",lw=1.)
        ax.plot(x["gas"],y,"o",mfc="none",color="#176897",ms=6,label="Gas alone" if j==0 else None)
        ax.plot(x["joint"],y,"s",ms=3.5,color="#c14c09",label="Gas and stars" if j==0 else None)
    ax.text(.045,.955,title,va="top",transform=ax.transAxes)
    ax.legend(loc="upper left",bbox_to_anchor=(.01,.9),ncol=2,frameon=False,handlelength=.8,columnspacing=1.1)
    ax.set_yticks(np.arange(10)[::-1],[f"{t['host']}  {t['angle']}°" for t in sel])
    ax.tick_params(top=True,right=True)
    ax.set_ylim(-.7,12.3)
    ax.set_xlim(-.05*max(v["joint"] for v in sel),1.1*max(v["joint"] for v in sel))
    ax.xaxis.set_major_locator(plt.MaxNLocator(5,prune="both"))
    ax.axhline(1.5,color=".8",lw=.6)
    ax.axhline(.5,color=".8",lw=.6)
fig.supxlabel("Smallest maximum speed residual (km/s)",fontsize=10,y=.018)
fig.subplots_adjust(left=.16,right=.985,bottom=.115,top=.98)
for ext in ("png","pdf"):
    fig.savefig("joint."+ext,dpi=165)
print("LOS_JOINT_VERIFIED")
