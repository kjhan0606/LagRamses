"""Predict an unresolved stellar rms speed after one gas calibration per donor."""
import sys
import csv
import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import brentq
from scipy.ndimage import gaussian_filter
sys.path.insert(0,".")
from native import frame, unit, write, SI


def read(path):
    with open(path+".csv") as f:
        return list(csv.DictReader(f))


hosts = ("m11b","m11c","m11d","m11e","m11h","m11i","m11q","m11v")
grids = (512,256,384)
target = ("m11b","m11c","m11h")
radii = np.arange(7.25,10.,.5)
nodes = np.arange(1,161)/8
angles = range(0,360,45)
inc = np.pi/3
c,s = np.cos(inc),np.sin(inc)
tensors,fields = {},{}
for j,name in enumerate(hosts):
    archive = read(f"profiles{j}")
    for n in grids:
        sel = [x for x in archive if x["host"]==name and x["sign"]=="0" and int(x["n"])==n]
        np.testing.assert_array_equal(nodes,[float(x["r"]) for x in sel])
        b,d,q = [nodes/SI*np.array([float(x[k]) for x in sel]) for k in ("bar","total","Q")]
        assert np.all(d>b) and np.all(d>0) and np.all(q>0)
        fields[name,n] = b,d-b,q
    for row in read(f"tensors{j}"):
        key = name,row["host"],int(row["n"]),int(row["aperture"]),row["kind"]
        assert key not in tensors and row["donor"]==name
        tensors[key] = np.array([[float(row[f"a{i}{k}"]) for k in range(3)] for i in range(3)])

obs = read("rotation")
dx,npix = .1,440
coord = dx*(np.arange(npix)-(npix-1)/2)
sky = np.hypot(coord[:,None],coord[None,:]/c)
f = s*coord[:,None]/sky
mask = np.floor(2*radii)[:,None,None]==np.floor(2*sky)
kernels = {b:gaussian_filter(np.stack([mask*f,mask*f*f]),(0.,0.)+(b/(2.354820045*dx),)*2,
                            mode="constant",truncate=4.).reshape(2,6,-1) for b in (1,2)}


def response(gas,normal,e1,angle,beam):
    phi = np.deg2rad(angle)
    X = np.cos(phi)*e1+np.sin(phi)*np.cross(normal,e1)
    Y = np.cross(normal,X)
    los = s*Y+c*normal
    u = gas[:,:3]@X
    r = np.hypot(u,gas[:,:3]@Y)
    weight = gas[:,3]*gas[:,7]
    i,j = [np.floor(v/dx+npix/2).astype(int) for v in (u,gas[:,:3]@(c*Y-s*normal))]
    pix = i*npix+j
    numer,denom = kernels[beam]
    den = denom@np.bincount(pix,weights=weight,minlength=npix**2)
    assert den.min()>0
    vg = numer@np.bincount(pix,weights=weight*(gas[:,4:7]@los),minlength=npix**2)/den
    # Transpose the original interpolation and beam operator onto 160 speed nodes.
    ix = np.minimum((r*8).astype(int),159)
    frac = r*8-ix
    assert min(frac)>=0 and max(frac)<=1.00000001
    factor = weight*s*u/np.maximum(r,1.e-12)
    A = []
    for row,norm in zip(numer,den):
        y = row[pix]*factor/norm
        q = np.bincount(ix,weights=y*(1-frac),minlength=161)
        q += np.bincount(ix+1,weights=y*frac,minlength=161)
        A.append(q[1:])
    return np.array(A),vg,los,np.array([-s*np.sin(phi),s*np.cos(phi),c])


def match(A,b,d,goal):
    lower = max(0.,np.max(-b/d))
    def residual(k):
        v = A@np.sqrt(np.maximum(b+k*d,0.))
        return v@v-goal@goal
    upper = max(1.,lower*2)
    while residual(upper)<0:
        upper *= 2
        assert upper<1.e5
    trials = [residual(t) for t in np.linspace(lower,upper,41)]
    assert np.min(np.diff(trials))>=-1.e-8
    if trials[0]>1.e-8:
        return None
    k = brentq(residual,lower,upper,xtol=1.e-13) if trials[0]<0 else lower
    assert abs(residual(k))<1.e-6
    return k


def rms(v):
    return np.sqrt(v@v/len(v))


fits,views = [],[]
for host in target:
    with np.load(host+".npz",allow_pickle=False) as src:
        gas,star = src["gas"],src["star"]
    normal = frame(gas,10.)
    e1 = unit(np.cross(normal,np.eye(3)[np.argmin(abs(normal))]))
    for angle in angles:
        for beam in (1,2):
            old = [r for r in obs if r["host"]==host and int(r["beam"])==beam and int(r["angle"])==angle]
            assert len(old)==6
            if not all(int(t["valid"]) and int(t["regular"]) for t in old):
                continue
            np.testing.assert_array_equal(radii,[float(t["r"]) for t in old])
            A,vg,los,l = response(gas,normal,e1,angle,beam)
            raw = np.array([float(t["gas"]) for t in old])
            assert min(rms(raw-vg),rms(raw+vg))<1.e-7
            for grid in grids:
                b,native,q = fields[host,grid]
                vn,vq = A@np.sqrt(b+native), A@np.sqrt(q)
                if grid==512:
                    for val,k in ((vn,"total"),(vq,"Q")):
                        np.testing.assert_allclose(val,[float(t[k]) for t in old],atol=1.e-7,rtol=0)
                for calibration,goal in (("gas",raw),("circular",vn),("qumond",vq)):
                    meta = dict(host=host,angle=angle,beam=beam,n=grid,calibration=calibration)
                    scales,scatter = {},[]
                    for donor in hosts:
                        if donor==host:
                            continue
                        d = fields[donor,grid][1]
                        k = match(A,b,d,goal)
                        err = None
                        if k is not None:
                            speed = A@np.sqrt(np.maximum(b+k*d,0.))
                            err = rms(speed-goal)
                            scatter.append(err)
                            scales[donor] = k
                        fits.append(dict(**meta,donor=donor,scale=k,rotation_rms=err,
                                         gas_rms=rms(raw),goal_rms=rms(goal),q_residual=rms(vq-raw)))
                    for aperture in (10,15,20):
                        def moment(kind,donor=host):
                            mat = tensors[donor,host,0 if kind=="kinetic" else grid,aperture,kind]
                            return l@mat@l
                        y = np.sqrt(moment("kinetic"))
                        take = np.linalg.norm(star[:,:3],axis=1)<=aperture
                        m = star[take,3]
                        v = star[take,4:7]@los
                        check = np.sqrt(np.average((v-np.average(v,weights=m))**2,weights=m))
                        np.testing.assert_allclose(y,check,rtol=1.e-10)
                        bar = moment("bar")
                        newton = np.sqrt(bar+moment("total"))
                        mond = np.sqrt(bar+moment("Q"))
                        values = np.array([np.sqrt(bar+k*moment("transfer",d)) for d,k in scales.items()])
                        half = np.array([np.sqrt(bar+k*moment("half",d)) for d,k in scales.items()])
                        assert np.isfinite(np.r_[y,newton,mond,values,half]).all()
                        ok = len(values)==7
                        med = np.median(values) if ok else None
                        gap = abs(mond-med) if ok else None
                        views.append(dict(**meta,aperture=aperture,count=len(values),stellar=y,native=newton,Q=mond,
                                          median=med,lo=min(values) if ok else None,hi=max(values) if ok else None,
                                          calibration_rms=np.median(scatter) if ok else None,
                                          angle_error=max(abs(values-half)) if ok else None,
                                          gap=gap,native_error=abs(y-newton),q_error=abs(y-mond),
                                          halo_error=abs(y-med) if ok else None,
                                          half_pass=int(2*abs(y-newton)<gap) if ok else None,
                                          all_pass=int(all(2*abs(y-newton)<abs(values-mond))) if ok else None,
                                          inside=int(min(values)<=mond<=max(values)) if ok else None))
    print(host,flush=True)
assert len(views)==18*3*3*3 and len(fits)==18*3*3*7
write("views",views)
write("fits",fits)

summary = []
for host,beam in (("m11b",1),("m11b",2),("m11c",2),("m11h",2)):
    for aperture in (10,15,20):
        for calibration in ("gas","circular","qumond"):
            group = [t for t in views if t["host"]==host and t["beam"]==beam and t["aperture"]==aperture
                     and t["calibration"]==calibration]
            fine = [t for t in group if t["n"]==512]
            assert len(fine)==(8 if host=="m11b" else 1)
            by = {(r["angle"],r["n"]):r for r in group}
            changes = [abs(t[k]-by[t["angle"],512][k]) for t in group for k in ("native","Q","median")
                       if t[k] is not None and by[t["angle"],512][k] is not None]
            g = [t for t in fine if t["count"]==7]
            row = dict(host=host,beam=beam,aperture=aperture,calibration=calibration,n=len(fine),complete=len(g))
            for k in ("stellar","native","Q","median","lo","hi","calibration_rms","gap","native_error","q_error","halo_error"):
                row[k] = np.median([t[k] for t in g]) if g else None
            for k in ("half_pass","all_pass","inside"):
                row[k] = sum(t[k] for t in g)
            row["grid_error"] = max(changes)
            row["angle_error"] = max((t["angle_error"] for t in g),default=None)
            summary.append(row)
write("summary",summary)
plt.rcParams.update({"font.size":10,"pdf.fonttype":42,"xtick.direction":"in","ytick.direction":"in"})
fig,axes = plt.subplots(1,2,figsize=(9.0,5.65),sharex=True,sharey=True,gridspec_kw={"wspace":0})
panel = [v for v in views if v["aperture"]==20 and v["n"]==512 and
         ((v["host"]=="m11b" and v["beam"]==1) or v["host"]!="m11b")]
vals = [t[k] for t in panel for k in ("stellar","native","Q","lo","hi") if t[k] is not None]
for ax,cal,title in zip(axes,("gas","qumond"),("Gas rotation","QUMOND circular motion")):
    subset = [t for t in panel if t["calibration"]==cal]
    for j,v in enumerate(subset):
        y = 9-j
        if v["count"]==7:
            ax.plot([v["lo"],v["hi"]],[y+.23]*2,lw=1.1,c="#126596")
            ax.plot(v["median"],y+.23,"o",ms=4.,color="#126596",label="Other haloes" if j==0 else None)
        ax.plot(v["Q"],y-.23,"s",ms=4.,color="#C95614",label="QUMOND" if j==0 else None)
        ax.plot(v["native"],y,"^",ms=4.8,markerfacecolor="none",markeredgecolor="#68616F",label="Native force" if j==0 else None)
        ax.plot(v["stellar"],y,"x",ms=5.,color="black",label="Stars" if j==0 else None)
    ax.axhline(1.5,color=".78",lw=.7)
    ax.axhline(.5,color=".78",lw=.7)
    ax.text(.04,.965,title,va="top",transform=ax.transAxes)
    ax.set_yticks(np.arange(10)[::-1],[f"{x['host']}  {x['angle']}°" for x in subset])
    ax.tick_params(top=True,right=True)
    ax.legend(loc="upper left",bbox_to_anchor=(.01,.925),ncol=2,frameon=False,handlelength=.9,columnspacing=1.)
    ax.set_xlim(min(vals)-2,max(vals)+2)
    ax.set_ylim(-.65,12.55)
    ax.xaxis.set_major_locator(plt.MaxNLocator(5,prune="both"))
fig.supxlabel("Stellar line-of-sight rms speed (km/s)",fontsize=10,y=.018)
fig.subplots_adjust(left=.16,right=.988,bottom=.107,top=.98)
for ext in ("png","pdf"):
    fig.savefig("los."+ext,dpi=165)
print("LOS_SCORE_VERIFIED")
