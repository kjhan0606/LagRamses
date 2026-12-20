"""Measure stellar axis ratios in two fixed windows without target kinematics."""
import csv
import hashlib
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.optimize import least_squares
from scipy.stats import binned_statistic_2d


def read(name):
    with open(name) as f:
        return list(csv.DictReader(f))


def write(name, rows):
    with open(name+".csv", "x") as f:
        w = csv.DictWriter(f,list(rows[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def angle(q,t=.2):
    return np.rad2deg(np.arccos(np.sqrt(np.clip((q*q-t*t)/(1-t*t),0.,1.))))


def delta(a,b):
    return (a-b+90.)%180.-90.


def xy(x,y,pa):
    t = np.deg2rad(pa)
    return x*np.sin(t)+y*np.cos(t), x*np.cos(t)-y*np.sin(t)


def ellipse(x,y,q,pa):
    u,v = xy(x,y,pa)
    return np.hypot(u,v/q),np.arctan2(v/q,u)


def image_data(file,ir):
    with fits.open(file,memmap=False) as hdus:
        h = next(h for h in hdus if h.data is not None and h.data.ndim==2)
        img = h.data.copy()
        hdr = h.header.copy()
    if ir:
        for key in list(hdr):
            if key.startswith(("A_","B_","AP_","BP_")):
                del hdr[key]
    return img,WCS(hdr).celestial


def grid(name,band,ra,dec):
    ir = band=="IR"
    if ir:
        im,mask = "NGC5088.phot.1.fits","NGC5088.1.final_mask.fits"
    else:
        row, = [r for r in images if r["name"]==name and r["band"]==band]
        assert row["status"]=="downloaded"
        im,mask = paths = [row[k]["file"] for k in ("image","mask")]
        for path, k in zip(paths,("image","mask")):
            assert path.startswith("images/") and path.endswith("_"+k+".fits")
            code = hashlib.sha256(Path(path).read_bytes()).hexdigest()
            assert code==row[k]["sha256"]
            pixels[path]=code
    image,wcs = image_data(im,ir)
    flags,other = image_data(mask,ir)
    assert image.shape==flags.shape
    area = abs(np.linalg.det(wcs.pixel_scale_matrix))*3600**2
    assert .18<area<.6
    j,i = np.where((flags==0)&np.isfinite(image))
    sky = wcs.pixel_to_world(i,j)
    check = other.pixel_to_world(i[::100],j[::100])
    assert sky[::100].separation(check).arcsec.max()<.15
    from astropy.coordinates import SkyCoord
    centre = SkyCoord(ra,dec,unit="deg")
    a,b = centre.spherical_offsets_to(sky.transform_to(centre.frame))
    edges = np.arange(-150.,151.,3.)
    pts = .5*(edges[1:]+edges[:-1])
    z = binned_statistic_2d(a.arcsec,b.arcsec,image[j,i],statistic="median",bins=(edges,edges)).statistic
    count = np.histogram2d(a.arcsec,b.arcsec,bins=(edges,edges))[0]
    good = np.isfinite(z)&(count*area>=4.5)
    X,Y = np.meshgrid(pts,pts,indexing="ij")
    x,y,z = X[good],Y[good],z[good]
    outer = z[np.hypot(x,y)>115]
    sky = np.median(outer)
    noise = np.median(np.abs(outer-sky))*1.4826
    assert len(outer)>300 and noise>0
    return x,y,(z-sky)/noise


def fit(x,y,z,q,pa,r0,plane=True,start=None):
    # Free intensity at the middle radius, positive scale length and local sky.
    def calc(p,jac=False):
        q1,t,logamp,logs,bg = p[:5]
        u,v = xy(x,y,np.rad2deg(t))
        r = np.maximum(np.hypot(u,v/q1),1.e-8)
        h = np.exp(logs)
        flux = np.exp(logamp+(r0-r)/h)
        if jac:
            deriv = [flux*v*v/(r*h*q1**3),flux*u*v*(1/q1**2-1)/(r*h),
                     flux,flux*(r-r0)/h,np.ones(len(r))]
            if plane:
                deriv.extend([x/r0,y/r0])
            return np.column_stack(deriv)
        result = flux+bg-z
        if plane:
            result += (x*p[5]+y*p[6])/r0
        return result
    lower = [.205,-10.,-8.,np.log(3.),-np.inf]
    upper = [.99,10.,12.,np.log(300.),np.inf]
    if plane:
        lower += [-np.inf]*2
        upper += [np.inf]*2
    def run(seed):
        return least_squares(calc,seed,jac=lambda p:calc(p,True),bounds=(lower,upper),
                             loss="soft_l1",f_scale=1.5,max_nfev=180)
    if start is None:
        seed = [q,np.deg2rad(pa),np.log(np.clip(np.median(z),1.,1.e4)),np.log(24.),0.]
        if plane:
            seed += [0.,0.]
        alt = seed.copy()
        alt[:2] = [.63,np.deg2rad((pa+65.)%180)]
        best = min((run(seed),run(alt)),key=lambda f:f.cost)
    else:
        best = run(start)
    Q,t,la,lh = best.x[:4]
    h = np.exp(lh)
    ok = best.success and .21<Q<.985 and 3.1<h<295. and -7.9<la<11.9
    return dict(q=Q,pa=np.rad2deg(t)%180,inc=angle(Q),inc10=angle(Q,.1),inc25=angle(Q,.25),
                amp=np.exp(la),scale=h,gradient=np.exp(la)/h,n=len(z),ok=int(ok),
                abs_resid=np.median(np.abs(best.fun))),best.x


def scatter(j):
    return np.sqrt(7.*np.var(j))


images = json.loads(Path("images.json").read_text())["results"]
s4g = json.loads(Path("s4g.json").read_text())
sources = {r["name"]:r for r in read("centres.csv")}
opt = {(r["name"],r["variant"]):r for r in read("optical.csv")}
outside = [r for r in read("audit.csv") if r["dr10"]=="0"]
assert len(outside)==17
targets = [r for r in outside if r["supported"]=="7" and int(r["rings"] or 0)>=5 and r["inc_window"]=="1"]
expected = ["J100550-441338","J100916-431959","J130213-145817","J132019-123420"]
assert sorted([r["name"].split()[-1] for r in targets])==expected
pixels,details,recovery,rows,decisions = {},[],[],[],[]
for src in sorted(targets,key=lambda s:s["name"]):
    name = src["name"]
    tag = name.split()[-1]
    bands = ["g","z"]+(["IR"] if tag==expected[-1] else [])
    point = sources[name]
    beam = float(src["beam_arcsec"])
    gas_pa = float(src["hi_pa_deg"])
    gas_q = np.cos(np.deg2rad(float(src["hi_inc_deg"])))
    anchor = opt[name,"z_outer"]
    q,pa = float(anchor["q"]),float(anchor["pa_deg"])
    for band in bands:
        X,Y,Z = grid(name,band,float(point["ra"]),float(point["dec"]))
        for zone,low in enumerate((2.,4.)):
            r0 = beam*(low+1.)
            fits_all = []
            for mode in ("base","flat","centre_g","gas_window"):
                centre = opt[name,"g_outer"] if mode=="centre_g" else anchor
                x = X-float(centre["east_arcsec"])
                y = Y-float(centre["north_arcsec"])
                wq,wp = (gas_q,gas_pa) if mode=="gas_window" else (q,pa)
                r,t = ellipse(x,y,wq,wp)
                sectors = np.floor((t%np.pi)*8/np.pi).astype(int)%8
                inside = (r>=low*beam)&(r<(low+2)*beam)
                area = np.pi*wq*((low+2)**2-low**2)*beam**2
                cover = inside.sum()*9./area
                info = dict(target=tag,band=band,zone=zone,centre_radius=r0)
                if mode=="base":
                    # Use the actual image footprint but draw no intensity from it.
                    testq = .51 if q>.61 else .62
                    testpa = (pa+14.)%180
                    tr,_ = ellipse(x,y,testq,testpa)
                    sim = 8*np.exp((r0-tr)/27.)+3.+.01*x-.025*y
                    test,_ = fit(x[inside],y[inside],sim[inside],q,pa,r0)
                    assert test["ok"] and abs(test["q"]-testq)<1.e-5 and abs(delta(test["pa"],testpa))<.001
                    recovery.append(dict(**info,truth_q=testq,truth_pa=testpa,fit_q=test["q"],fit_pa=test["pa"]))
                best = None
                for skip in range(-1,8 if mode=="base" else 0):
                    use = inside & (sectors!=skip)
                    data,par = fit(x[use],y[use],Z[use],wq,wp,r0,mode!="flat",best)
                    if skip==-1:
                        best = par
                        fits_all.append(data)
                    details.append(dict(**info,mode=mode,omitted=skip,coverage=cover,**data))
                    if mode=="base" and skip==-1:
                        base_area = cover
                        min_sector = min(np.bincount(sectors[inside],minlength=8))
            main = fits_all[0]
            sample = [d for d in details if d["target"]==tag and d["band"]==band and
                      d["zone"]==zone and d["omitted"]>=0]
            assert len(sample)==8
            inc_jk = scatter([d["inc"] for d in sample])
            grad_jk = scatter([d["gradient"] for d in sample])
            pa_jk = scatter([delta(d["pa"],main["pa"]) for d in sample])
            supported = (base_area>=.8 and min_sector>=6 and all(d["ok"] for d in fits_all+sample)
                         and main["gradient"]>2*grad_jk)
            deviation = max(abs(d["inc"]-main["inc"]) for d in fits_all)
            leave = max(abs(d["inc"]-main["inc"]) for d in sample)
            stable = supported and max(inc_jk,deviation,leave)<=2.
            rows.append(dict(**info,**main,coverage=base_area,min_sector=min_sector,
                             inc_jk=inc_jk,pa_jk=pa_jk,grad_jk=grad_jk,variant_max=deviation,
                             omission_max=leave,good_fits=sum(d["ok"] for d in fits_all+sample),
                             supported=int(supported),stable=int(stable)))
            print(tag,band,zone,round(main["inc"],2),round(inc_jk,2),stable,flush=True)
    both = []
    for zone in (0,1):
        group = [d for d in rows if d["target"]==tag and d["zone"]==zone]
        spread = np.ptp([d["inc"] for d in group])
        passes = all(d["stable"] for d in group) and spread<=2.
        both.append(passes)
        decisions.append(dict(target=tag,zone=zone,inc_spread=spread,bands=len(group),
                              supported=sum(d["supported"] for d in group),consistent=int(passes)))
    print(tag,"two windows",all(both),flush=True)
assert len(details)==216 and len(rows)==len(recovery)==18 and len(pixels)==16
for stem,arr in (("summary",rows),("recovery",recovery),("details",details),("candidates",decisions)):
    write(stem,arr)
Path("pixels.sha256").write_text("".join(f"{v}  {p}\n" for p,v in sorted(pixels.items())))

plt.rcParams.update({"font.size":11,"legend.fontsize":11,"axes.labelsize":11})
fig,axes = plt.subplots(1,4,figsize=(12,4.5),sharey=True)
fig.subplots_adjust(left=.065,right=.988,bottom=.20,top=.98,wspace=0)
for ax,tag,src in zip(axes,expected,sorted(targets,key=lambda s:s["name"])):
    ax.set_xlim(-.45,1.45)
    ax.set_ylim(.12,1.24)
    ax.set_yticks(np.arange(.2,1.01,.2))
    ax.grid(axis="y",alpha=.2)
    ax.set_xticks([0,1],["2–4","4–6"])
    ax.tick_params(direction="in",top=True,right=True,pad=5)
    ax.text(.5,.96,tag,ha="center",va="top",transform=ax.transAxes)
    if tag==expected[-1]:
        ax.axhline(s4g["axis_ratio"],lw=1.,ls="--",color=".25")
    for band,shift,col in zip(["g","z","IR"],[-.13,0.,.13],["#13706f","#b44923","#224789"]):
        for row in rows:
            if row["band"]!=band or row["target"]!=tag:
                continue
            xx = row["zone"]+shift
            qs = [d["q"] for d in details if d["band"]==band and d["target"]==tag and d["zone"]==row["zone"]]
            ax.plot([xx,xx],[min(qs),max(qs)],lw=1.5,color=col)
            ax.plot(xx,row["q"],"o",mec=col,mfc=col if row["supported"] else "white",
                    label=band if row["zone"]==0 else None)
    ax.legend(frameon=False,loc="upper center",bbox_to_anchor=(.5,.91),ncol=3,
              handlelength=.8,columnspacing=.65,handletextpad=.3)
axes[0].set_ylabel("Stellar axis ratio")
fig.supxlabel("Semimajor axis (H I beam widths)",y=.045,fontsize=11)
fig.savefig("shapes.png",dpi=140)
print("STELLAR_RINGS_VERIFIED")
