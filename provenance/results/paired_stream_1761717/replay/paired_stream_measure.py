"""Reproduce matched Euler and gravity tests from compact cell and spectral records."""
import csv
from math import fsum
from pathlib import Path
import json
import numpy as np

METHODS = ("llf", "hllc", "mc")


def save(name, rows):
    with open(name+".csv", "x", newline="") as f:
        wr = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        wr.writeheader()
        wr.writerows(rows)


def planes():
    from paired_shock_compare import solution, population
    from paired_shock_profile import shock
    table = []
    clock = None
    for size in (32, 64):
        for kind in ("collision", "shear"):
            for method in METHODS + (("strong",) if kind == "collision" else ()):
                tag = f"{kind}_{size}_{method}"
                with np.load(tag+".npz") as f:
                    first, last, t, h, end = (f[k] for k in ("first","last","clock","history","end"))
                if clock is None:
                    clock = t
                np.testing.assert_array_equal(t, clock)
                if method == "llf":
                    initial = first
                np.testing.assert_array_equal(first, initial)
                assert t.shape == (241,4) and h.shape == (240,5,2,9)
                lev, key = first[:, :2].astype(int).T
                m = 2**lev
                w = 8.**(-lev)
                pos = (key % m+.5)/m
                assert fsum(w) == 1. and m.min() == size and m.max() == 2*size
                dt = t[-1,2]-t[0,2]
                r, u = [fsum(w*q) for q in first[:,2:4].T]
                U = fsum(w*abs(first[:,4]/first[:,2]))
                def totals(y):
                    rho, heat = y[:, :2].T
                    assert min(rho.min(), heat.min()) > 0
                    return np.array([fsum(w*i) for i in
                                     (rho, heat, heat+.5*(y[:,2:]**2).sum(1)/rho)])
                early, late = totals(first[:,2:]), totals(last)
                for q, values in ((early,h[0,0]),(late,end)):
                    np.testing.assert_allclose(q,values[:,[0,5,4]].sum(0),rtol=5.e-12,atol=0.)
                np.testing.assert_allclose(early[0],late[0],rtol=2.e-12,atol=0.)
                corr = fsum((h[:,3,:,5]-h[:,2,:,5]).ravel())
                np.testing.assert_allclose(late[2]-early[2],corr,atol=3.e-10*u,rtol=0.)
                d, e = last[:, :2].T
                row = dict(flow=kind,mesh=size,method=method,dt=dt,z=1/t[-1,1]-1,
                           energy_drift=late[2]/early[2]-1.,heat=late[1]/u-1.,net=corr/u,
                           shock_cells="",projected="",central="",mass_error="",energy_error="",
                           density_L1="",pressure_L1="",velocity_L2="")
                if kind=="collision":
                    p = solution(r,u,U,dt)
                    stats = population(last,key % m,m,w,r,u,p,U,dt)
                    P, R, a, continuum = shock(r,u,U,dt)
                    np.testing.assert_allclose([p["exact_S"],p["shock"]],[continuum,a],rtol=1.e-12,atol=0.)
                    b = 3./16.
                    x = abs(pos-.5)
                    slab = x < b
                    f = np.clip(.5+m*(a-x),0,1)
                    ref_r = r*(1.+f*(R-1.))
                    ref_u = f*P*u+(1.-f)*(u+.5*r*U**2)-.5*((1.-f)*r*U)**2/ref_r
                    def measure(rho, heat):
                        return fsum((w*rho/r*np.log(heat/u/(rho/r)**(5./3.)))[slab])
                    projected, measured = measure(ref_r,ref_u), measure(d,e)
                    np.testing.assert_allclose([projected,measured],
                                               [stats["projected_centre_S"],stats["centre_S"]],
                                               rtol=2.e-12,atol=0.)
                    E = e+.5*(last[:,2:]**2).sum(1)/d
                    E0 = u+.5*r*U**2
                    row.update(projected=projected/continuum, central=measured/continuum,
                               shock_cells=a*size, density_L1=stats["density_L1"],
                               pressure_L1=stats["pressure_L1"],
                               mass_error=fsum((w*d)[slab])/(2*r*(b+U*dt))-1.,
                               energy_error=fsum((w*E)[slab])/(2*(b*E0+U*dt*(E0+2*u/3)))-1.)
                else:
                    phase = 4*np.pi*(pos-U*dt)
                    v = U*np.column_stack((np.ones_like(pos),np.cos(phase),np.sin(phase)))
                    dv = last[:,2:]/d[:,None]-v
                    row.update(velocity_L2=np.sqrt(fsum(w*d*(dv**2).sum(1))/r)/U,
                               density_L1=fsum(w*abs(d-r))/r,pressure_L1=fsum(w*abs(e-u))/u)
                table.append(row)
                print(tag,*[f"{row[k]:.7g}" for k in ("energy_drift","heat","pressure_L1")],
                      row["central"] or row["velocity_L2"])
    save("waves",table)


def spec(x,n):
    m = len(x)
    assert x.shape == (m,)*3 and m%n==0 and x.min()>0.
    q = m//n
    field = x.reshape(n,q,n,q,n,q).mean(axis=(1,3,5))
    field = field/field.mean()-1
    f = np.fft.fftn(field,norm="forward")
    np.testing.assert_allclose(np.sum(abs(f)**2),np.mean(field**2),rtol=2.e-13,atol=0.)
    return f


def mask(n,lo,hi):
    k = np.arange(n)
    j = np.minimum(k,n-k)**2
    rad = j[:,None,None]+j[None,:,None]+j[None,None,:]
    return (rad>lo**2)&(rad<=hi**2)


def live():
    rows = []
    band = mask(16,0,7)
    assert band.sum()==1418
    for tag in ("strong",)+METHODS:
        with np.load(f"cdm_{tag}.npz") as f:
            raw, h, end = f["base"], f["history"], f["end"]
        if tag=="strong":
            prior = raw
        np.testing.assert_array_equal(raw[:,:4],prior[:,:4])
        np.testing.assert_array_equal(raw[0],prior[0])
        a = raw[:,1]
        j = int(np.searchsorted(a,1./48.))
        w = (1./48.-a[j-1])/(a[j]-a[j-1])
        def blend(x):
            return x[j-1]*(1.-w)+x[j]*w
        modes = np.array([spec(x.reshape((16,)*3),16)[band] for x in raw[:,9:]])
        growth = blend(modes)-modes[0]
        if tag=="strong":
            ref = growth
        if tag=="llf":
            np.testing.assert_array_equal(raw,prior)
        energy = np.r_[h[:,0,:,5].sum(axis=1),end[:,5].sum()]
        net = np.r_[0.,np.cumsum((h[:,3,:,5]-h[:,2,:,5]).sum(axis=1))]
        audit = json.loads(Path("cdm_"+tag+".json").read_text())
        np.testing.assert_allclose([blend(energy)/energy[0],blend(net)/energy[0]],
                                   [audit["z47"][k] for k in ("U_over_U0","commit_over_U0")],
                                   rtol=0.,atol=3e-13)
        rows.append(dict(method=tag, z=47, U=blend(energy)/energy[0],net=blend(net)/energy[0],
                         vector_shift=np.linalg.norm(growth-ref)/np.linalg.norm(ref),
                         final_z=1/a[-1]-1,below_minimum=audit["thermal"]["n_below"],
                         min_ratio=audit["thermal"]["minimum_K_ratio"]))
        print(tag, rows[-1])
    save("cdm",rows)

def compare():
    """Compare the complex density contrast vectors after restriction to the same 32^3 grid."""
    import itertools
    from scipy.fft import rfftn
    rows = []
    energy = []
    field = {}
    clock = None
    for model in ("limit128","limit64")+METHODS:
        for branch in ("newtonian","qumond"):
            tag = model+"_"+branch
            with np.load(tag+".npz") as rec:
                initial, final, t = (rec[k] for k in ("initial","final","clock"))
            if clock is None:
                clock = t
            np.testing.assert_array_equal(t,clock)
            if branch=="newtonian":
                first = initial
            np.testing.assert_array_equal(first,initial)
            if model=="limit64":
                reference = initial
            if model in METHODS:
                np.testing.assert_array_equal(reference,initial)
                report = json.loads(Path(tag+".json").read_text())
                assert report["steps"] == 68
                energy.append(dict(method=model,gas=branch,heat=report["final_U_over_U0"]-1,
                                   dlogK=report["thermal"]["dlogK"],n_below=report["thermal"]["n_below"],
                                   min_ratio=report["thermal"]["minimum_K_ratio"],
                                   min_T_mu=report["min_T_over_mu"], mass_drift=report["max_abs_mass_drift"],
                                   poisson=report["worst_residual"],imbalance=report["peak_phantom_imbalance"],
                                   correction=report["commit_dU_over_U0"]))
            change = spec(final,32)-spec(initial,32)
            field[model,branch] = change
            # Second reduction order and real FFT, independent of spec.
            def reduced(x):
                while len(x)>32:
                    x = sum(x[i::2,j::2,k::2] for i,j,k in itertools.product((0,1),repeat=3))/8.
                return rfftn(x/x.mean()-1,norm="forward")
            np.testing.assert_allclose(change[:,:,:17],reduced(final)-reduced(initial),atol=2.e-15,rtol=0.)
        field[model,"difference"] = field[model,"qumond"]-field[model,"newtonian"]
    for left,right in (("limit64","limit128"),("llf","limit64"),("hllc","llf"),
                       ("mc","hllc"),("hllc","limit64"),("mc","limit64"),("mc","llf")):
        for lo, hi in ((0,7),(7,15),(7,10),(10,15)):
            subset = mask(32,lo,hi)
            count = int(subset.sum())
            if (lo,hi) in ((0,7),(7,15)):
                assert count == (1418 if lo==0 else 12728)
            for what in ("difference","qumond","newtonian"):
                a,b = [field[k,what][subset] for k in (left,right)]
                assert 0 < np.linalg.norm(b)
                norm = np.linalg.norm
                dist = norm(a-b)/norm(b)
                gain = np.vdot(b,a).real/norm(b)**2
                transverse = norm(a-gain*b)/norm(b)
                np.testing.assert_allclose(dist**2,(gain-1)**2+transverse**2,rtol=2e-10,atol=1.e-21)
                rows.append(dict(test=left,reference=right,band=f"{lo}_{hi}",signal=what,
                                 count=count,absolute=norm(a-b),baseline=norm(b),
                                 relative=dist,gain=gain,orthogonal=transverse,
                                 cosine=np.vdot(a,b).real/(norm(a)*norm(b))))
                if what=="difference" and (lo,hi) in ((0,7),(7,15)):
                    print(left,right,lo,hi,f"relative={dist:.8g} gain={gain:.8g} orthogonal={transverse:.8g}")
    save("growth",rows)
    save("thermal",energy)
    print("Matched 68 steps through z",1/clock[-1,1]-1)


if __name__=="__main__":
    import sys
    if sys.argv[1] == "waves":
        planes()
        live()
    elif sys.argv[1] == "growth":
        compare()
    else:
        raise ValueError("Pass waves or growth")
