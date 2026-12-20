"""Relative peculiar gravity of the gas at fixed positions on the parent mesh."""
import json
from pathlib import Path
import re
import sys

import h5py
import numpy as np
from scipy.fft import irfftn, rfftn

from peak_l13_matter import cic
from peak_uniform_force import forces
from peak_z9_flow import N, read_mesh, read_rows
from peak_z9_peaks import EPOCH, SHIFTS, masks, sphere
from ramses_snapshot_units import M_PER_KPC, physical_units


def rms(g):
    return np.sqrt((g*g).sum(0).mean())


def particles(root, info, rhs):
    """Reconstruct the simultaneous Newtonian potential and check the logged energy."""
    assert info["particles"] == N**3
    dm = np.zeros_like(rhs)
    with h5py.File(root/"output_00001/data_00001.h5") as f:
        p = f["particles"]
        assert p["mass"].shape == (N**3,)
        for i in range(0,N**3,131072):
            sl = slice(i,i+131072)
            xyz = np.column_stack([p[f"x_{k}"][sl] for k in (1,2,3)])
            np.testing.assert_allclose(p["mass"][sl],info["cdm_mass"]/N**3,rtol=1.e-8,atol=0)
            assert np.isfinite(xyz).all() and xyz.min()>=0 and xyz.max()<=1
            cic(dm,xyz*N-.5)
    np.testing.assert_allclose(dm.mean(),1,atol=1.e-13,rtol=0)
    d = info["saved"]
    om,a = d["omega_m"],d["aexp"]
    total = rhs + (dm-1)*info["cdm_mass"]*(1.5*om*a)
    k = -4*N**2*np.sin(np.pi*np.arange(N)/N)**2
    lap = k[:,None,None]+k[None,:,None]+k[None,None,:N//2+1]
    lap[0,0,0] = 1
    spec = rfftn(total)/lap
    spec[0,0,0] = 0
    phi = irfftn(spec)
    check = sum(np.roll(phi,1,i)+np.roll(phi,-1,i)-2*phi for i in range(3))*N**2
    err = np.linalg.norm(check-total)/np.linalg.norm(total)
    assert err < 1.e-9
    grad4 = np.array([(8*(np.roll(phi,1,i)-np.roll(phi,-1,i))-
                      (np.roll(phi,2,i)-np.roll(phi,-2,i)))*N/12 for i in range(3)])
    energy = -rms(grad4)**2/(3*om*a)
    log = (root/"rank_0.log").read_text()
    assert log.index("HDF5 output:") < log.rindex("FFT direct solve DONE") < log.rindex("Main step=")
    step, val = re.findall(r"Main step=\s*(\d+).*?epot=\s*(\S+)",log)[-1]
    assert int(step)==info["steps"]
    tol = 0.5*10**(np.floor(np.log10(abs(float(val))))-2)
    assert abs(energy-float(val))<=tol,(energy,val,tol)
    g = np.array([(np.roll(phi,1,i)-np.roll(phi,-1,i))*N/2 for i in range(3)])
    return g, dict(native_energy=energy,logged=float(val),tolerance=tol,residual=err)


def native(root, expected):
    """Check each stored QUMOND acceleration at its actual Cartesian cell."""
    from lcdm_g205_spatial_refinement_z49 import CHILD_BITS, grid_parent_coordinates

    out = np.full_like(expected,np.nan)
    with h5py.File(root/"output_00001/data_00001.h5") as f:
        a = f["amr/level_8"]
        g = f["gravity/level_8"]
        for i in range(0,N**3//8,65536):
            sl = slice(i,i+65536)
            centre = np.column_stack([a[f"xg_{k}"][sl] for k in (1,2,3)])
            index = (2*grid_parent_coordinates(centre,8)[:,None,:]+CHILD_BITS).reshape(-1,3)
            for k in range(3):
                out[k][tuple(index.T)] = g[f"f_{k+1}"][8*i:8*(i+65536)]
    assert np.isfinite(out).all()
    delta = out-expected
    error = rms(delta)/rms(expected)
    peak = np.abs(delta).max()/rms(expected)
    assert error < 1.e-7,(error,peak)
    return dict(relative_l2=error,max_component_over_global_rms=peak)


def alignment(m, x, y):
    """A common scaling and the lower limit for independent signed cell scalings."""
    w = m/m.sum()
    x,y = x-w@x,y-w@y
    xx,xy,yy = (np.sum(a*b,axis=1) for a,b in ((x,x),(x,y),(y,y)))
    alpha = (w@xy)/(w@xx)
    local = np.divide(xy,xx,out=np.zeros_like(xy),where=xx>0)
    err = [np.sqrt((w@np.sum((y-k*x)**2,axis=1))/(w@yy)) for k in (alpha,local[:,None])]
    assert err[1]<=err[0]+1.e-12 and err[0]<=1+1.e-12
    np.testing.assert_allclose(err[0]**2,1-(w@xy)**2/((w@xx)*(w@yy)),atol=1.e-12)
    return dict(scale=alpha,residual=err[0],transverse=err[1])


def fields(name, epoch):
    root = Path(name)
    info = json.loads((root/"summary.json").read_text())
    d = info["saved"]
    assert info["leaves"]==N**3
    cube,meta = read_mesh(name,epoch)
    density = cube[...,0].copy()
    del cube
    np.testing.assert_allclose(density.max()-1,info["final"]["maximum"],rtol=1.e-11)
    u = physical_units(root/"output_00001/data_00001.h5",d["aexp"],d["boxlen_ini"],d["h0"],d["omega_m"])
    scale = u.box_kpc*M_PER_KPC/u.time_seconds**2
    a0 = 1.2e-10/scale
    rhs = (density-density.mean())*(1.5*d["omega_m"]*d["aexp"]*d["gas_mass_code"])
    gn,gq,en,eq = forces(rhs,a0)
    result = dict(scale=scale,a0_code=a0,poisson=[en,eq],newton=rms(gn),qumond=rms(gq))
    if name=="l":
        gl,result["energy"] = particles(root,info,rhs)
        result["lcdm"] = rms(gl)
    else:
        assert info["stars"]==info["sinks"]==0
        result["native"] = native(root,gq)
        result["logged"] = info["final_rms_force"]
        result["fractional_error"] = rms(gq)/result["logged"]-1
        assert abs(result["fractional_error"])<1.e-6, result
    gn *= scale
    gq *= scale
    out = {"gas":gn,"qumond":gq}
    if name=="l":
        gl *= scale
        out["lcdm"] = gl
    return density,out,result


def internal(m, dx, g):
    """Project accelerations on the inward displacement, normalized by rms radius."""
    w = m/m.sum()
    x = dx-w@dx
    f = g-w@g
    r2 = w@(x*x).sum(1)
    power = w@(f*f).sum(1)
    amp = -(w@(x*f).sum(1))/np.sqrt(r2)
    assert abs(amp)<=np.sqrt(power)*(1+1.e-12)
    return dict(inward=amp,rms=np.sqrt(power))


def test():
    x = sphere(2).astype(float)
    w = np.arange(len(x))+1.
    f = -2*x + [6.,-2.,4.]
    a = internal(w,x,f)
    b = internal(w,x+[1,2,3],f+[70.,30.,-40.])
    np.testing.assert_allclose([a["rms"],a["inward"]],[b["inward"]]*2)
    np.testing.assert_allclose(internal(w,x,np.cross(x,[2.,3.,4.]))["inward"],0,atol=1.e-13)
    scaled = alignment(w,x,f)
    np.testing.assert_allclose(list(scaled.values()),[-2,0,0],atol=1.e-13)
    rotated = alignment(np.ones(len(x)),x,np.cross(x,[2.,3.,4.]))
    np.testing.assert_allclose(list(rotated.values()),[0,1,1],atol=1.e-13)
    np.testing.assert_allclose(internal(w,x,-f)["inward"],-a["inward"])


def measure(density, fields, p, radius):
    dx = sphere(radius)
    samples = []
    comparisons = []
    for offset in np.vstack((np.zeros(3,dtype=int),SHIFTS)):
        idx = tuple(((p+dx+offset)%N).T)
        mass = density[idx]
        local = {key:g[(slice(None),)+idx].T for key,g in fields.items()}
        if not samples:
            cut = mass.copy()
            cut[cut.argmax()] = 0
            weights = [mass,cut]
        else:
            weights = [mass]
        for m in weights:
            comparisons.append({k:alignment(m,local["gas"],g) for k,g in local.items() if k!="gas"})
            samples.append({k:internal(m,dx,g) for k,g in local.items()})
    result = {}
    for k in fields:
        v = np.array([s[k]["inward"] for s in samples])
        result[k] = dict(**samples[0][k],inward_range=[v.min(),v.max()])
        if k!="gas":
            result[k].update(comparisons[0][k])
            for key in ("residual","transverse"):
                values = [c[k][key] for c in comparisons]
                result[k][key+"_range"] = [min(values),max(values)]
        # Avoid ratios if the gas term vanishes or changes sign.
        if k!="gas" and all(s["gas"]["inward"]>0 for s in samples):
            ratio = v/np.array([s["gas"]["inward"] for s in samples])
            result[k].update(ratio=ratio[0],ratio_range=[ratio.min(),ratio.max()])
    return result


def run(mode):
    cases = {"early":["q","l"],"q":["q"],"fine":["fine"],"pair":["q","l"]}[mode]
    epoch = .02000715729523397 if mode=="early" else EPOCH
    cat = np.load("reference.npz",allow_pickle=False)
    points = {str(i+1):p for i,p in enumerate(cat["q_xyz"])}
    for pilot in read_rows("pilot.tsv"):
        points[pilot["sample_signs"]] = np.array([int(pilot["i"+k]) for k in "xyz"])
    selected = [str(i+1) for i in np.flatnonzero(masks(cat["q_at_q"])["stable_core_three_axes"])]
    assert len(points)==62 and len(selected)==4
    report = dict(epoch=epoch,selected=selected,fields={},sites={})
    for name in cases:
        rho,fs,meta = fields(name,epoch)
        report["fields"][name] = meta
        for label,p in points.items():
            row = report["sites"].setdefault(label,dict(xyz=p.tolist()))
            row[name] = [measure(rho,fs,p,r) for r in (2,4)]
        if name=="q" and mode!="early":
            for i,p in enumerate(cat["q_xyz"]):
                for j,r in enumerate((2,4)):
                    mean = rho[tuple(((p+sphere(r))%N).T)].mean()
                    np.testing.assert_allclose(mean,cat["q_at_q"][j,i,0],rtol=1.e-12)
        del fs,rho
    return report


if __name__=="__main__":
    test()
    print(json.dumps(run(sys.argv[1]),indent=2,allow_nan=False))
