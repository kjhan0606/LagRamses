"""Check line-of-sight gas moments against three-dimensional angular momentum."""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.interpolate import RegularGridInterpolator
from scipy.io import FortranFile
from scipy.ndimage import gaussian_filter
from scipy.special import ndtr

from peak_gas_impulse import read
from peak_line_phase import phase_error, verify
from ramses_snapshot_units import M_PER_KPC, MSUN_G
from peak_spin_budget import coords, window

# Match patch/cuRamses/{cooling_module,units}.f90, including default-real X.
MH = 1.66e-24
KB = 1.3806200e-16
X = float(np.float32(.76))
R = 32
check = np.testing.assert_allclose


def chemistry(path, nh, t2):
    with path.open("rb") as stream, FortranFile(stream, "r", header_dtype="<u4") as f:
        n,t = map(int, f.read_ints("<i4"))
        assert (n,t)==(161,101)
        h, temp = f.read_reals("<f8"), f.read_reals("<f8")
        check(h, np.linspace(-10,6,n), rtol=0., atol=1.e-12)
        check(temp, np.linspace(-2,9,t), rtol=0., atol=1.e-12)
        for _ in range(10):
            assert f.read_reals("<f8").size==n*t
        mu = f.read_reals("<f8").reshape(n,t,order="F")
        logs = f.read_reals("<f8").reshape(n,t,6,order="F")
        assert stream.tell()==path.stat().st_size
    assert np.isfinite(logs).all() and np.all((mu>.5)&(mu<1.3))
    # Normalize on table nodes. Interpolate fractions, not log densities, so
    # the interpolant preserves total hydrogen even at the ionization edge.
    frac = 10**(logs-h[:,None,None])
    check(frac[:,:,1]+frac[:,:,2],1.,atol=1.e-12,rtol=0)
    check(frac[:,:,0],frac[:,:,2]+frac[:,:,4]+2*frac[:,:,5],atol=2.e-8,rtol=0)
    check(mu,1/(X*frac.sum(axis=2)),rtol=2.e-7,atol=0)
    points = np.stack([np.log10(nh),np.log10(t2)],axis=-1)
    grid = np.stack([frac[:,:,1],frac[:,:,2],mu],axis=-1)
    neutral, ion, mean = np.moveaxis(RegularGridInterpolator((h,temp),grid,bounds_error=True)(points),-1,0)
    check(neutral+ion,1.,atol=2.e-12,rtol=0)
    assert neutral.min()>=0 and neutral.max()<=1.+1.e-12
    return nh*neutral, t2*mean


def covariance(x, v, weight):
    w = weight.ravel()
    w = w/w.sum()
    r, u = x.reshape(-1,3), v.reshape(-1,3)
    return ((r-w@r)*w[:,None]).T @ (u-w@u)


def split(c):
    # The two entries for each axis come from distinct perpendicular views.
    a = np.array([c[1,2],c[2,0],c[0,1]])
    b = np.array([c[2,1],c[0,2],c[1,0]])
    return dict(j=a-b, symmetric=a+b, view_a=2*a, view_b=-2*b)


def cell_cdf(delta, width, span):
    """CDF of a thermal Gaussian plus uniform expansion across one cell."""
    if span == 0:
        return ndtr(delta/width)
    assert span>0
    # Use the lower tail of the primitive for either sign of the argument.
    def primitive(z):
        return z*ndtr(z) + np.exp(-.5*z*z)/np.sqrt(2*np.pi)
    d = -np.abs(delta)
    left = width/span*(primitive((d+.5*span)/width)-primitive((d-.5*span)/width))
    return np.where(delta > 0, 1.-left, left)


def cell_test():
    nodes, weights = np.polynomial.legendre.leggauss(32)
    for span in (0.,1.253,3.167,3.42):
        x = np.linspace(-16,16,961)
        s = np.linspace(.8,1.2,len(x))
        actual = cell_cdf(x,s,span)
        reference = ndtr((x[:,None]-.5*span*nodes)/s[:,None]) @ (.5*weights)
        check(actual,reference,atol=2.e-15,rtol=1.e-14)
        assert np.min(np.diff(actual))>=-1.e-15
    return True


def spectrum(mass, speed, width, dv, span=0.):
    # The last index spans the line of sight. Integrate each local Gaussian
    # over channels within ten sigma. Accumulate without a 4D temporary.
    assert mass.shape==speed.shape==width.shape
    size = mass.shape[0]
    assert mass.shape==(size,)*3 and width.min()>0
    i,j,k = np.nonzero(mass>0)
    m,v,s = [a[i,j,k] for a in (mass,speed,width)]
    half = int(np.ceil(np.max(np.abs(v)+10*s+.5*span)/dv))+2
    assert half<2048
    channels = np.arange(-half,half+1)*dv
    nc = len(channels)
    cube = np.zeros((size*size,nc))
    radius = int(np.ceil((10*s.max()+.5*span)/dv))+1
    offset = np.arange(-radius,radius+1)
    for start in range(0,len(v),2048):
        sl = slice(start,start+2048)
        idx = np.rint(v[sl,None]/dv).astype(int)+half+offset
        edges = (idx-half-.5)*dv-v[sl,None]
        fraction = cell_cdf(edges+dv,s[sl,None],span)-cell_cdf(edges,s[sl,None],span)
        assert fraction.min()>=-1.e-15
        valid = (idx>=0)&(idx<nc)
        pix = i[sl]*size+j[sl]
        np.add.at(cube,(np.broadcast_to(pix[:,None],idx.shape)[valid],idx[valid]),
                  (fraction*m[sl,None])[valid])
    cube = cube.reshape(size,size,nc)
    check(cube.sum(axis=-1),mass.sum(axis=-1),atol=1.e-14*mass.max(),rtol=2.e-12)
    return cube, channels


def view(mass, v, width, dx, axis, dv, store=None, span=0.):
    order = [i for i in range(3) if i!=axis]+[axis]
    cube, ch = spectrum(*(a.transpose(order) for a in (mass,v[...,axis],width)),dv,span)
    # A centred Gaussian beam with sigma = 2 pixels. Pad by its full support.
    pad = 10
    blurred = gaussian_filter(np.pad(cube,((pad,pad),(pad,pad),(0,0))),
                              (2.,2.,0.),mode="constant",truncate=5.)
    check(blurred.sum(),mass.sum(),rtol=1.e-12,atol=0)
    zero = blurred.sum(axis=-1)
    first = blurred @ ch
    xy = (np.indices(zero.shape)-(len(zero)-1)/2)*dx
    col = np.zeros(3)
    for j,component in enumerate(order[:2]):
        col[component] = np.sum(xy[j]*(first-zero*(first.sum()/zero.sum())))/zero.sum()
    if store is not None:
        if dv==.25:
            # Quantization adds dv^2/12 at fine sampling of these thermal profiles.
            ref = np.average(width**2+v[...,axis]**2,weights=mass)+span**2/12+dv**2/12
            check(np.sum(blurred @ (ch**2))/mass.sum(),ref,atol=1.e-10,rtol=1.e-11)
        store.update(velocity=ch, integrated=blurred.sum(axis=(0,1)),
                     mass=zero, momentum=first)
    return col


def checks():
    x = coords(16)
    w = window(x,6)[0]
    sigma = np.full(w.shape,.7)
    # A symmetric velocity gradient and rigid rotation give identical spectra
    # along z. The other view distinguishes zero spin from true rotation.
    for sign in (-1,1):
        v = np.zeros_like(x)
        v[...,2] = x[...,1]*.2
        v[...,1] = sign*x[...,2]*.2
        c = covariance(x,v,w)
        target = .2*np.sum(w*x[...,1]**2)/w.sum()
        check(split(c)["j"], [(1-sign)*target,0.,0.],atol=1.e-12)
        projected = np.column_stack([view(w,v,sigma,1.,i,.25) for i in range(3)])
        check(projected,c-np.diag(np.diag(c)),atol=1.e-12)
        if sign<0:
            reference = spectrum(w,v[...,2],sigma,.25)[0]
        else:
            np.testing.assert_array_equal(spectrum(w,v[...,2],sigma,.25)[0],reference)
    return True


def analyse(key, centre, prior, maps):
    label = key[0]
    index = int(key[1])
    state, meta = read(key,centre,index,primitives=True)
    root = Path(meta["file"]).parent
    num = root.name[-5:]
    info = dict(tuple(t.strip() for t in line.split("=")) for line in
                (root/f"info_{num}.txt").read_text().splitlines() if line.count("=")==1)
    cfg = dict(tuple(t.strip().lower() for t in line.split("!")[0].split("=")) for line in
               Path(key,"effective.nml").read_text().splitlines() if line.split("!")[0].count("=")==1)
    assert cfg["cooling"]==".true." and cfg["cooling_method"]=="'original'"
    for k in ("self_shielding","neq_chem","delayed_cooling"):
        assert cfg[k]==".false."
    assert all(float(cfg[k].replace("d","e"))==0 for k in ("t2_star","jeans_ncells"))
    dx = meta["dx_kpc"]
    sl = slice(len(state[0])//2-R,len(state[0])//2+R)
    rho,vel,_,p = state
    vel = np.moveaxis(vel[:,sl,sl,sl],0,-1)*meta["vunit_ms"]/1000
    rho,p = rho[sl,sl,sl],p[sl,sl,sl]
    xyz = coords(2*R)
    weight = np.maximum(1-(xyz*xyz).sum(axis=-1)/R**2,0)**3
    xyz *= dx
    nh = rho*float(info["unit_d"])*X/MH
    t2 = (p/rho)*(100*meta["vunit_ms"])**2*MH/KB
    hi,temp = chemistry(root/f"cooling_{num}.out",nh,t2)
    thermal = np.sqrt(temp*KB/MH)/1.e5
    mass = hi*weight*MH*(100*dx*M_PER_KPC)**3/MSUN_G
    mass_h = nh*weight*MH*(100*dx*M_PER_KPC)**3/MSUN_G
    gas = split(covariance(xyz,vel,mass_h))["j"]
    previous = prior["rows"][label][str(R)]["vectors"]["end" if index else "start"]
    check(gas,previous,atol=3.e-15,rtol=1.e-10)
    bulk = np.average(vel.reshape(-1,3),axis=0,weights=mass.ravel())
    vel -= bulk
    # H(a) from the simulated matter, vacuum and curvature components.
    om,ol,ok = meta["omega"]
    a = meta["a"]
    h = float(info["H0"])*1.e5/3.08e24 * np.sqrt(om/a**3+ok/a**2+ol)*M_PER_KPC/1.e3
    def extrema(x):
        return [x[weight>0].min(),x[weight>0].max()]
    result = dict(meta=meta, mass_hi_msun=mass.sum(), neutral_fraction=mass.sum()/mass_h.sum(),
                  nh_cm3=extrema(nh), temperature_k=extrema(temp), thermal_kms=extrema(thermal),
                  bulk_kms=bulk, hubble_kms_kpc=h, gas_j=gas)
    for kind, speed in (("peculiar",vel),("expanding",vel+h*xyz)):
        span = h*dx if kind=="expanding" else 0.
        c = covariance(xyz,speed,mass)
        exact = split(c)
        if kind=="expanding":
            check(exact["j"],result["peculiar"]["j"],rtol=1.e-10,atol=1.e-13)
        result[kind] = row = dict(**exact, covariance=c, sampled={},cell_velocity_span_kms=span)
        for dv in (.25, 4.):
            inferred = np.zeros((3,3))
            for axis in range(3):
                archive = {}
                inferred[:,axis] = view(mass,speed,thermal,dx,axis,dv,archive,span)
                if index and axis==2:
                    for field,array in archive.items():
                        maps[f"{key}_{kind}_{dv}_{field}"] = array
            out = split(inferred)
            offdiag = c-np.diag(np.diag(c))
            # Quantizing at bin centres cannot change the recovered mean by
            # more than half a bin. The symmetric padded beam preserves it.
            assert np.max(abs(inferred-offdiag)) < R*dx*dv + 1.e-12
            error = np.linalg.norm(out["j"]-exact["j"])
            row["sampled"][dv] = dict(**out, error=error)
        row["phase"] = {}
        for dv in (.25,1.,2.,4.):
            ph = phase_error(xyz,speed,thermal,mass,dv,split,span)
            row["phase"][dv] = ph
            if dv in row["sampled"]:
                check(ph["bias_at_zero"], row["sampled"][dv]["j"]-exact["j"],atol=2.e-13,rtol=1.e-10)
        print(key,kind,*(f"{np.linalg.norm(exact[k]):.7g}" for k in ("j","symmetric")),
              *(f"{row['sampled'][dv]['error']:.7g}" for dv in (.25,4.)),flush=True)
    return result


def main(site, models):
    assert __debug__ and checks() and verify() and cell_test()
    prior = json.loads(Path("previous.json").read_text())
    meta = json.loads(Path("site.json").read_text())
    assert site==meta["site"]==prior["site"]
    centre = np.asarray(prior["centre"],dtype=int)
    np.testing.assert_array_equal(centre,np.asarray(meta["shifted_box"])*16384)
    results, maps = {}, {}
    print("state field norm_j norm_symmetric error_dv0.25 error_dv4")
    for model in models:
        for t in (0,1):
            key = f"{model}{t}"
            results[key] = analyse(key,centre,prior,maps)
    with Path("phase.txt").open("w") as f:
        print("state field dv shared_rms independent_rms envelope",file=f)
        for key,data in results.items():
            for kind in ("peculiar","expanding"):
                for dv,stats in data[kind]["phase"].items():
                    print(key,kind,dv,*(f"{stats[k]:.6g}" for k in
                                        ("shared_rms","independent_rms","envelope")),file=f)
    np.savez_compressed("spectra.npz",**maps)
    Path("summary.json").write_text(json.dumps(dict(site=site,centre=centre,units="kpc km/s",
        radius_cells=R,states=results),default=lambda x:x.tolist(),indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main(*sys.argv[1:])
