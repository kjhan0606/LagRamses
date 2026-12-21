"""Certified one-parameter upper and lower bounds for the six speeds and two stellar rms speeds."""
import sys
import heapq
import numpy as np
import matplotlib.pyplot as plt
sys.path.insert(0,".")
from previous import (hosts, grids, angles, fields, response, obs, read, write, tensors, target,
                      frame, rms, unit, radii)


def minimize(A,b,d,goal,bar,dh,star,k0):
    # Two optimization problems use the same gas data, with and without stellar moments.
    B = np.r_[b,bar]
    D = np.r_[d,dh]
    assert min(D)>0 and k0>0
    matrix = np.zeros((8,162))
    matrix[:6,:160] = A
    matrix[6:,160:] = np.eye(2)
    y = np.r_[goal,star]
    lo = max(0.,np.max(-B/D))

    assert k0>=lo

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
    k,e,r,n = solve(8)
    assert e>=eg-1.01e-6
    return dict(gas_scale=kg,gas_only=eg,gasfit_star=max(abs(rg[6:])),scale=k,joint=e,
                stellar=max(abs(r[6:])),gas=max(abs(r[:6])),iterations=n+ng,
                **{f"res{i}":a for i,a in enumerate(r)})


orders = ("gas","circular","qumond")
old = {(t["host"],int(t["angle"]),int(t["beam"]),int(t["n"]),t["calibration"],t["donor"]):t
       for t in read("oldfits")}
baseline = {(t["host"],int(t["angle"]),int(t["beam"]),int(t["n"]),t["mode"]):float(t["joint"])
            for t in read("baseline") if t["aperture"]=="20"}
data = {}
for j,donor in enumerate(hosts):
    for row in read(f"resolved{j}"):
        assert donor==row["donor"]
        idx = (row["host"],int(row["angle"]),row["split"],donor,int(row["n"]),row["kind"],int(row["side"]))
        assert idx not in data
        data[idx] = row
trials,best,checks = [],[],[]
splits = ("metal","birth","sky")
for host in target:
    with np.load(host+".npz",allow_pickle=False) as f:
        gas = f["gas"]
    normal = frame(gas,10.)
    e1 = unit(np.cross(normal,np.eye(3)[np.argmin(abs(normal))]))
    for angle in angles:
        for beam in (1,2):
            prev = [u for u in obs if u["host"]==host and int(u["beam"])==beam and int(u["angle"])==angle]
            assert len(prev)==6
            if not all(int(u["valid"]) and int(u["regular"]) for u in prev):
                continue
            raw = np.array([float(u["gas"]) for u in prev])
            A,vg,los,l = response(gas,normal,e1,angle,beam)
            assert min(rms(raw-vg),rms(raw+vg))<1.e-7
            for n in grids:
                b,dm,q = fields[host,n]
                for mode,goal in zip(orders,[raw,A@np.sqrt(b+dm),A@np.sqrt(q)]):
                    key = (host,angle,beam,n,mode)
                    for split in splits:
                        def pair(kind,donor=host,field="value"):
                            mesh = 0 if kind=="kinetic" else n
                            idx = (host,angle,split,donor,mesh,kind)
                            return np.array([float(data[idx+(i,)][field]) for i in (0,1)])
                        bar = pair("bar")
                        kin = pair("kinetic")
                        cross = pair("kinetic",field="cross")
                        fraction = pair("kinetic",field="fraction")
                        rhalf = pair("kinetic",field="rhalf")
                        nat = bar+pair("total")
                        alt = bar+pair("Q")
                        assert min(np.r_[kin,nat,alt])>0
                        assert abs(fraction.sum()-1)<1.e-9 and abs(cross@fraction)<1.e-8
                        if split!="sky":
                            np.testing.assert_array_equal(cross,np.zeros(2))
                        star = np.sqrt(dict(gas=kin,circular=nat,qumond=alt)[mode])
                        tag = dict(host=host,angle=angle,beam=beam,n=n,split=split)
                        if mode=="gas":
                            for j in (0,1):
                                x = kin[j]+cross[j]
                                checks.append(dict(**tag,side=j,fraction=fraction[j],rhalf=rhalf[j],
                                                   kinetic=np.sqrt(kin[j]),native=np.sqrt(nat[j]),Q=np.sqrt(alt[j]),
                                                   cross=cross[j],corrected=np.sqrt(x) if x>0 else "",
                                                   residual2=x-nat[j]))
                        pieces = []
                        for donor in hosts:
                            if donor==host:
                                continue
                            fit = old[key+(donor,)]
                            k0 = float(fit["scale"])
                            d = fields[donor,n][1]
                            speed = A@np.sqrt(np.maximum(b+k0*d,0))
                            assert abs(rms(speed-goal)-float(fit["rotation_rms"]))<1.e-7
                            dh = pair("transfer",donor)
                            rec = minimize(A,b,d,goal,bar,dh,star,k0)
                            pieces.append(dict(**tag,mode=mode,donor=donor,**rec))
                        trials.extend(pieces)
                        w = min(pieces,key=lambda u:u["joint"])
                        # The reverse triangle inequality bounds the error in the combined rms.
                        assert w["joint"]>=baseline[key]-2.e-6
                        best.append(dict(**tag,mode=mode,global_fit=baseline[key],donor=w["donor"],
                                         scale=w["scale"],joint=w["joint"],gas=w["gas"],stellar=w["stellar"],
                                         under2=sum(p["joint"]<=2 for p in pieces)))
    print(host,flush=True)
assert len(best)==486 and len(trials)==3402 and len(checks)==324
write("best",best)
write("trials",trials)
write("checks",checks)
report = []
for name,beam in (("m11b",1),("m11b",2),("m11c",2),("m11h",2)):
    for split in splits:
        for mode in orders:
            f = [t for t in best if t["mode"]==mode and t["host"]==name and t["beam"]==beam and t["split"]==split]
            base = [t for t in f if t["n"]==512]
            idx = {t["angle"]:t for t in base}
            assert len(base)==(8 if name=="m11b" else 1)
            vals = [t["joint"] for t in base]
            report.append(dict(host=name,beam=beam,split=split,mode=mode,views=len(base),
                               below2=sum(t["under2"]>0 for t in base),
                               global_fit=np.median([t["global_fit"] for t in base]),
                               joint=np.median(vals),low=min(vals),high=max(vals),
                               grid=max(abs(t["joint"]-idx[t["angle"]]["joint"]) for t in f)))
write("report",report)

plt.rcParams.update({"font.size":10,"pdf.fonttype":42,"xtick.direction":"in","ytick.direction":"in"})
fig,axes = plt.subplots(1,2,figsize=(9,4.9),sharey=True,gridspec_kw={"wspace":0})
for ax,mode,title in zip(axes,("qumond","gas"),("QUMOND prediction","Simulated motions")):
    sel = [v for v in best if v["split"]=="metal" and v["n"]==512 and v["mode"]==mode
           and ((v["host"]=="m11b" and v["beam"]==1) or v["host"]!="m11b")]
    for j,x in enumerate(sel):
        y = 9-j
        other, = [t for t in best if t["split"]=="birth" and
                  all(t[k]==x[k] for k in ("n","host","beam","angle","mode"))]
        ax.plot([x["global_fit"],max(x["joint"],other["joint"])],[y,y],color=".65",lw=.9)
        ax.plot(x["global_fit"],y,"o",mfc="none",color=".2",ms=5,label="All stars" if j==0 else None)
        ax.plot(x["joint"],y+.15,"s",ms=4,color="#b34609",label="Metallicity" if j==0 else None)
        ax.plot(other["joint"],y-.15,"^",ms=5,color="#12699f",label="Age" if j==0 else None)
    ax.text(.045,.96,title,va="top",transform=ax.transAxes)
    ax.legend(loc="upper left",bbox_to_anchor=(.01,.90),ncol=3,frameon=False,handlelength=.8,columnspacing=1.)
    ax.set_yticks(np.arange(10)[::-1],[f"{t['host']}  {t['angle']}°" for t in sel])
    ax.tick_params(top=True,right=True)
    ax.set_ylim(-.7,12.3)
    ax.set_xlim(0,1.12*max(v["joint"] for v in best if v["split"]!="sky" and v["mode"] in ("gas","qumond") and v["n"]==512))
    ax.xaxis.set_major_locator(plt.MaxNLocator(6,prune="both"))
    for y in (.5,1.5):
        ax.axhline(y,color=".8",lw=.6)
fig.supxlabel("Smallest maximum speed residual (km/s)",fontsize=10,y=.018)
fig.subplots_adjust(left=.16,right=.985,bottom=.115,top=.98)
for ext in ("png","pdf"):
    fig.savefig("split."+ext,dpi=165)
print("SPLIT_SCORE_VERIFIED")
