"""Cold and pressure-supported dwarf predictions with intensity-weighted beam mixing."""
import csv
import json
from pathlib import Path
import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.spatial import cKDTree

K = 3.0856775814913673e19/1.e6
G = 4.30091727003628e-6
FWHM = np.sqrt(8*np.log(2))
maps = json.loads(Path("beams.json").read_text())["maps"]


def read(name):
    return np.genfromtxt(name+".csv",names=True,delimiter=",",dtype=None,encoding="utf8")


def write(name,rows):
    with open(name+".csv","x") as f:
        w = csv.DictWriter(f,list(rows[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def select(tab,key):
    return tab[np.logical_and.reduce([tab[k]==v for k,v in key.items()])]


def slope(rad, mass, x, width, dx):
    # Smooth the annular masses and areas with the same Gaussian. Differentiate both.
    pos = rad/dx
    j = np.floor(pos).astype(int)
    t = pos-j
    m = np.bincount(j,weights=mass*(1-t),minlength=int(600/dx)+2)
    m += np.bincount(j+1,weights=mass*t,minlength=len(m))
    assert np.isclose(m.sum(),mass.sum())
    r = np.arange(len(m))*dx
    def loggrad(val):
        def smooth(k):
            y = gaussian_filter1d(val,width/(dx*FWHM),order=k,mode="constant",truncate=6.)
            return np.interp(x,r,y)
        mean = smooth(0)
        assert np.all(mean>0)
        return x*smooth(1)/dx/mean
    return loggrad(m)-loggrad(r)


def projected_matrix(rad,theta,mass,a,inc,pa,beam,nphi,factor):
    # At target azimuth t fit [intercept, cos(t), sin(t)] to line centroids
    # with integrated intensity weights. The unknown systemic speed drops out.
    ci = np.cos(np.deg2rad(inc))
    major,minor,bpa = beam
    b = np.deg2rad(bpa-pa)
    U = np.array([[np.cos(b),-np.sin(b)],[np.sin(b),np.cos(b)]])
    precision = U@np.diag(FWHM/(factor*np.array([major,minor])))
    def coord(r,t):
        return np.column_stack([r*np.cos(t),r*ci*np.sin(t)])@precision
    phi = np.arange(nphi)*2*np.pi/nphi
    basis = np.stack([np.ones(nphi),np.cos(phi),np.sin(phi)],axis=1)
    sources = cKDTree(coord(rad,theta))
    coef, weight = [], []
    checks = []
    for radius in a:
        sep = cKDTree(coord(radius,phi)).sparse_distance_matrix(sources,5.,output_type="coo_matrix")
        sep.data = np.exp(-.5*sep.data**2)*mass[sep.col]
        mat = sep.tocsr()
        flux = np.asarray(mat.sum(axis=1)).ravel()
        assert flux.min()>0
        w = np.linalg.solve(basis.T@(flux[:,None]*basis),basis.T)[1]
        np.testing.assert_allclose((w*flux)@basis,[0,1,0],atol=1.e-11)
        # The projection sin(i) divides out in the deprojected speed.
        H = np.asarray(mat.T@w).ravel()
        np.testing.assert_allclose(H.sum(),0.,atol=1.e-10)
        c = H*np.cos(theta)
        coef.append(c)
        weight.append(np.asarray(mat.sum(axis=0)).ravel()/flux.sum())
        # Independent direct fit for a synthetic solid-body field plus systemic motion.
        signal = 31.+rad*np.cos(theta)
        obs = (mat@signal)/flux
        ans = np.linalg.lstsq(basis*np.sqrt(flux[:,None]),obs*np.sqrt(flux),rcond=None)[0]
        checks.append(abs(ans[1]-c@rad))
    assert max(checks)<1.e-8
    return np.array(coef),np.array(weight)


def score(v,a):
    n = len(a)//3
    log = np.log10(v**2/a)
    return log[-n:].mean()-log[:n].mean()


def I(x):
    return 2*np.log1p(x)+np.log1p(x*x)-2*np.arctan(x)


dm, checks, ref, disc = [read(t) for t in ("dense","checks","predictions","curves")]
cases = sorted(set((int(t["gal"]),int(t["task"]%4),str(t["gas"])) for t in checks))
assert len(cases)==12


def surface(gal,i,gas):
    if gal==47:
        with np.load("maps.npz") as f:
            image = f[f"gas{i}"]
        return image,310.,(18.,18.,0.)
    center = ("p3","iorio")[i//2]
    pa = (0,20)[i%2]
    with np.load(f"{center}_{pa}.npz") as f:
        image = f[gas]
    tag = "NA" if gas=="natural" else "R"
    rec, = [t for t in maps if t["file"]==f"DDO133_{tag}_X0_P_R.FITS" and t["position_angle_deg"]==pa]
    return image,pa,(*rec["beam_arcsec"],rec["beam_pa_deg"])


def accelerations(k):
    if k["gal"]==47:
        t = select(disc,{key:k[key] for key in ("task","mesh","ml")})
        return t["angle"],t["bar"],t["Q"]
    with np.load(f"planes{k['task']}.npz") as z:
        key = "_".join(k[j] for j in ("light","gas","mesh"))+"_"
        return z["radii"],z[key+"g_mean"][1],z[key+"q_mean"][1]


def solutions(diag, verify):
    for gal,i,gas in cases:
        group = checks[(checks["gal"]==gal)&(checks["task"]%4==i)&(checks["gas"]==gas)]
        inc = float(group["inc"][0])
        scale = (5200 if gal==47 else 3500)*np.pi/648000
        a = np.arange(120,211,15) if gal==47 else np.arange(66,166,11)
        image,pa,beam = surface(gal,i,gas)
        iy,ix = np.nonzero(image>0)
        assert image.shape==(512,512) and image.min()>=0
        mass = image[iy,ix]
        dx,dy = ix-255.5,iy-255.5
        rad = np.hypot(dx,dy)*.0625/scale
        theta = np.arctan2(dy,dx)
        sample = [(1.,256),(.5,256),(1.,128)]
        kernels = {pair:projected_matrix(rad,theta,mass,a,inc,pa,beam,pair[1],pair[0]) for pair in sample}
        footprint = np.any(np.concatenate([t[1] for t in kernels.values()])>0,axis=0)
        z = rad[footprint]
        kernels = {key:(v[:,footprint],w[:,footprint]) for key,(v,w) in kernels.items()}
        assert min(z)>=2 and max(z)<(302 if gal==47 else 250)
        # Evaluate the slope on the footprint and native ring centres only.
        x = np.r_[a,z]
        r = x*scale
        widths = [beam[0]/np.cos(np.deg2rad(inc))*j for j in (1.,2.)]
        slopes = {j:slope(rad,mass,x,width,.125) for j,width in enumerate(widths,1)}
        slope_err = [max(abs(slopes[j]-slope(rad,mass,x,width,.25))) for j,width in enumerate(widths,1)]
        diag.append(dict(gal=gal,i=i,gas=gas,pixels=len(z),rmin=min(z),rmax=max(z),
                         beam_major=beam[0],beam_minor=beam[1],beam_pa=beam[2],
                         w1=widths[0],w2=widths[1],slope_test1=slope_err[0],slope_test2=slope_err[1]))
        for t in group:
            key = {k:t[k].item() for k in ("gal","task","inc","gas","light","ml","mesh","host")}
            old = select(ref,key)
            np.testing.assert_array_equal(old["angle"],a)
            aa,bb,qq = accelerations(key)
            assert aa[0]<=min(x) and aa[-1]>=max(x)
            b,q = [np.interp(x,aa,g)*r*K for g in (bb,qq)]
            tab = select(dm,{"gal":gal,"host":key["host"]})
            assert tab["angle"][0]<=min(x) and tab["angle"][-1]>=max(x)
            fire = np.interp(x,tab["angle"],tab["dark"])*r*K
            c = t["fixed_core"]
            core = G*t["mass"]*I(r/c)/I(t["aperture"]/c)/r
            for law,v2 in (("vq",q),("fire",b+fire),("core_fixed",b+core)):
                # For DDO 47 the two QUMOND columns correspond to the same disc.
                if law=="vq" and key["host"]=="m11q":
                    continue
                n = len(a)
                np.testing.assert_allclose(np.sqrt(v2[:n]),old[law],atol=1.e-8,rtol=1.e-9)
                circ = score(old[law],a)
                verify.append(abs(circ-score(np.sqrt(v2[:n]),a)))
                yield key, law, v2, a, x, slopes, kernels, circ


def main():
    diag, rows, verify = [], [], []
    for key, law, v2, a, x, slopes, kernels, circ in solutions(diag, verify):
        n = len(a)
        for mult,sig in [(1,0)]+[(m,s) for m in (1,2) for s in (6,8,10)]:
            support = slopes[mult]*sig**2
            total = v2+support
            # With no physical stationary solution, bound the affected
            # pixels by the fraction of flux and the absolute leverage.
            invalid = total[n:]<=0
            centers_ok = min(total[:n])>0
            intrinsic = score(np.sqrt(total[:n]),a) if centers_ok else None
            speed = np.zeros_like(total[n:])
            speed[~invalid] = np.sqrt(total[n:][~invalid])
            for (factor,nphi),(T,W) in kernels.items():
                mixed = T@speed
                bad_flux = max(W@invalid)
                missing_weight = max(np.abs(T)@invalid)
                valid = bool(centers_ok and min(mixed)>0 and missing_weight<=1.e-6 and bad_flux<=1.e-6)
                corrected = mixed**2-support[:n]
                ok = valid and min(corrected)>0
                rows.append(dict(**key,law=law,width=mult,sigma=sig,response=factor,azimuths=nphi,
                    circular=circ,intrinsic=intrinsic,beam=score(mixed,a) if valid else None,
                    corrected=score(np.sqrt(corrected),a) if ok else None,valid=int(valid),
                    correction_ok=int(ok),bad_flux=bad_flux,missing_weight=missing_weight,
                    bad_centers=int(np.sum(total[:n]<=0)),invalid_pixels=int(invalid.sum()),
                    min_v2=min(total[:n])))
    assert len(verify)==512 and len(rows)==512*21
    write("contrasts",rows)
    write("response",diag)
    report = {"replay":max(verify)}
    for gal in (47,133):
        for law in ("vq","fire","core_fixed"):
            for tag in ("cold","supported"):
                rec = [x for x in rows if x["gal"]==gal and x["law"]==law and x["response"]==1
                       and x["azimuths"]==256 and (x["sigma"]==0)==(tag=="cold")]
                stats = dict(n=len(rec),valid=sum(x["valid"] for x in rec),corrected_n=sum(x["correction_ok"] for x in rec),
                             bad_flux=max(x["bad_flux"] for x in rec),bad_centers=sum(x["bad_centers"]>0 for x in rec))
                for k in ("circular","intrinsic","beam","corrected"):
                    vals = [x[k] for x in rec if x[k] is not None]
                    stats[k] = [min(vals),max(vals),sum(int(a>0) for a in vals)] if vals else []
                report[f"{gal}_{law}_{tag}"] = stats
    print(json.dumps(report,indent=2,allow_nan=False))


if __name__ == "__main__":
    main()
