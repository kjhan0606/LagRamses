"""Instantaneous physical expansion of gas selected at fixed comoving positions."""
import csv
import json
from pathlib import Path
import sys

import h5py
import numpy as np
from lcdm_g205_spatial_refinement_z49 import CHILD_BITS, grid_parent_coordinates
from ramses_snapshot_units import M_PER_KPC, physical_units

N = 256


def read_rows(name, sep="\t"):
    with open(name) as stream:
        return list(csv.DictReader(stream, delimiter=sep))


def read_mesh(root, target):
    path = Path(root)/"output_00001/data_00001.h5"
    with h5py.File(path, "r") as f:
        hdr = f["header"].attrs
        a, om, ob, h0, box = (float(np.asarray(hdr[k]).item()) for k in
                              ("aexp","omega_m","omega_b","h0","boxlen_ini"))
        assert int(np.asarray(hdr["levelmin"]).item())==8 and int(np.asarray(hdr["nboundary"]).item())==0
        np.testing.assert_allclose([om,ob,h0,box],[.315 if root=="l" else .0493017,.0493017,67.36,100],
                                   rtol=1.e-6,atol=0.)
        np.testing.assert_allclose(a,target,rtol=1.e-10,atol=0.)
        info = path.with_name("info_00001.txt").read_text().splitlines()
        pars = {k.strip():float(v) for k,v in (line.split("=",1) for line in info if "=" in line)
                if k.strip() in ("omega_k","omega_l")}
        ok, ol = pars["omega_k"], pars["omega_l"]
        assert abs(om+ok+ol-1)<1.e-10 and abs(ok)<1.e-6
        # These parents use the matter, curvature and constant Lambda terms of dadt.
        expansion = np.sqrt(om/a**3 + ok/a**2 + ol)
        units = physical_units(path,a,box,h0,om)
        speed = units.box_kpc*M_PER_KPC/units.time_seconds/1000
        # patch/cuRamses/units.f90 uses the same rounded Mpc for length
        # and time. Check the recorded units before converting both to SI.
        code_mpc_cm = 3.08e24
        np.testing.assert_allclose([units.box_kpc*M_PER_KPC*100,units.time_seconds],
                                   [a*box*code_mpc_cm/(h0/100),a*a*code_mpc_cm/(h0*1.e5)],
                                   rtol=1.e-11,atol=0.)
        proper_mpc = units.box_kpc/1000/N
        hubble = h0*1.e5/code_mpc_cm*expansion*M_PER_KPC
        np.testing.assert_allclose(speed,100*box/a,rtol=1.e-10)
        np.testing.assert_allclose(hubble*proper_mpc/speed,a*a*expansion/N,rtol=1.e-11,atol=0.)
        amr, gas = f["amr/level_8"], f["hydro/level_8"]
        assert amr["son_flag"].shape==(N**3,) and not amr["son_flag"][:].any()
        pos = np.column_stack([amr[f"xg_{i}"][:] for i in (1,2,3)])
        parents = grid_parent_coordinates(pos,8)
        keys = np.ravel_multi_index(parents.T,(N//2,)*3)
        assert np.all(np.bincount(keys,minlength=(N//2)**3)==1)
        # Do not assume the same MPI ordering across runs.
        fields = np.empty((N,N,N,5))
        for k in range(0,len(keys),65536):
            xyz = (2*parents[k:k+65536,None,:]+CHILD_BITS).reshape(-1,3)
            sl = slice(8*k,8*k+len(xyz))
            fields[tuple(xyz.T)] = np.column_stack([gas[f"uold_{i}"][sl] for i in range(1,6)])
    assert np.isfinite(fields).all() and fields[...,0].min()>0
    mean = fields[...,0].mean()
    np.testing.assert_allclose(mean,ob/om,rtol=3.e-6)
    if root!="failed":
        saved = json.loads(Path(root,"summary.json").read_text())["saved"]
        np.testing.assert_allclose([mean,a],[saved["gas_mass_code"],saved["aexp"]],rtol=1.e-12,atol=0)
    fields[...,1:4] /= fields[...,0,None]
    fields[...,4] -= .5*fields[...,0]*np.einsum("...i,...i->...",fields[...,1:4],fields[...,1:4])
    assert fields[...,4].min()>0
    fields[...,1:4] *= speed
    fields[...,0] /= mean
    return fields, dict(a=a,hubble_kms_mpc=hubble,proper_cell_mpc=proper_mpc)


def moment(mass, v, r, hubble):
    w = mass/mass.sum(axis=1,keepdims=True)
    x = r[None,:,:] - (w@r)[:,None,:]
    u = v - np.einsum("bi,bij->bj",w,v)[:,None,:]
    denom = np.einsum("bi,bij,bij->b",w,x,x)
    contraction = -np.einsum("bi,bij,bij->b",w,x,u)/(denom*hubble)
    total = u+hubble*x
    physical = np.einsum("bi,bij,bij->b",w,x,total)/denom
    np.testing.assert_allclose(physical/hubble,1-contraction,rtol=1.e-12,atol=1.e-13)
    return contraction


def controls():
    r = np.array([[2.,-1.,1.],[0.,0.,-2.],[1.,1.,0.],[-1.,0.,0.]])
    mass = np.array([[.3,1.,2.,5.]])
    for c in (-.4,0.,1.,1.7):
        v = [10.,-4.,3.]+np.cross([6.,7.,8.],r)-c*3*r
        np.testing.assert_allclose(moment(mass,v[None],r,3.),[c],atol=1.e-14)


def sample(data, meta, centres, radius):
    dx = np.indices((2*radius+1,)*3).reshape(3,-1).T-radius
    dx = dx[(dx*dx).sum(axis=1)<=radius**2]
    assert len(dx)=={2:33,4:257}[radius]
    r = dx*meta["proper_cell_mpc"]
    values = []
    for start in range(0,len(centres),128):
        xyz = (centres[start:start+128,None,:]+dx)%N
        group = data[tuple(xyz.transpose(2,0,1))]
        density = group[...,0]
        c = moment(density,group[...,1:4],r,meta["hubble_kms_mpc"])
        values.append(np.column_stack([density.mean(axis=1)-1,c]))
    return np.concatenate(values)


def compare(reference, new):
    out = {}
    for name,j in (("contrast",0),("velocity_kms",slice(1,4)),("thermal_code",4)):
        num = den = maximum = 0.
        for k in range(0,N,8):
            a = new[k:k+8,...,j] - (name=="contrast")
            diff = new[k:k+8,...,j]-reference[k:k+8,...,j]
            num += np.sum(diff**2)
            den += np.sum(a**2)
            maximum = max(maximum,np.max(np.abs(diff)))
        out[name] = dict(relative_l2=np.sqrt(num/den),rms=np.sqrt(num/N**3),max_component=maximum)
    return out


if __name__ == "__main__":
    MODE = sys.argv[1]
    assert MODE in ("early", "sensitivity", "late", "timestep")
    TARGET = .02000715729523397 if MODE == "early" else .10003091600664463
    controls()
    pilots = read_rows("pilot.tsv")
    catalog = read_rows("catalog.tsv")
    random = sorted((r for r in catalog if r["sample_signs"].startswith("random_")),
                    key=lambda r:int(r["source_index"]))
    assert [int(r["source_index"]) for r in random] == list(range(8192))
    names = [p["sample_signs"] for p in pilots]
    assert len(set(names))==len(pilots)==6
    peaks = {b:[r for r in catalog if r["sample_signs"].startswith(b+"_")] for b in ("q","l")}
    assert (len(peaks["q"]),len(peaks["l"]))==(54,13610)
    points = pilots + random + peaks["q"] + peaks["l"]
    populations = {"random":slice(6,8198),"q_peaks":slice(8198,8252),"l_peaks":slice(8252,None)}
    centres = np.array([[int(row["i"+k]) for k in "xyz"] for row in points])
    np.testing.assert_array_equal(centres[[names.index("l_PP"),names.index("q_PP")]],[[210,232,191],[244,168,81]])
    numerical = MODE in ("sensitivity","timestep")
    inputs = ("q",{"sensitivity":"failed","timestep":"fine"}.get(MODE,"l"))
    profiles = {}
    out = {"mode":MODE, "models":{}, "radii":{}}
    for root in inputs:
        cube, meta = read_mesh(root, TARGET)
        out["models"][root] = meta
        profiles[root] = {r:sample(cube,meta,centres,r) for r in (2,4)}
        if numerical:
            if root=="q":
                good = cube
            else:
                np.testing.assert_allclose(list(meta.values()),list(out["models"]["q"].values()),rtol=1.e-10,atol=0)
                out["numerical_difference_only"] = compare(cube,good)
                if MODE=="timestep":
                    extrema = {}
                    for label,field in (("coarse",good),("fine",cube)):
                        density = field[...,0]
                        peak = np.unravel_index(density.argmax(),density.shape)
                        extrema[label] = dict(peak_xyz=[int(i) for i in peak],peak_over_mean=density[peak],
                                              opposite_over_mean=(cube if label=="coarse" else good)[peak][0],
                                              above_100=int((density>100).sum()), rms_delta=float(density.std()))
                    out["extrema"] = extrema
        del cube

    if not numerical:
        rows = read_rows("apertures.csv",",")
        for root in inputs:
            for radius,y in profiles[root].items():
                ref = {r["site"]:float(r["final_delta"]) for r in rows
                       if r["model"]==root and int(r["radius_cells"])==radius}
                np.testing.assert_allclose(y[:6,0],[ref[name] for name in names],atol=1.e-12,rtol=1.e-10)

    for radius in (2,4):
        entry = out["radii"][radius] = {}
        for root in inputs:
            y = profiles[root][radius]
            assert np.isfinite(y).all()
            c = y[populations["random"],1]
            entry[root] = dict(random_contracting=int((c>1).sum()),random_inflow=int((c>0).sum()),
                               random_count=len(c),random_quantiles=np.quantile(c,[.05,.5,.95]).tolist(),
                               pilots={name:dict(delta=d,contraction=h,physical_rate_over_H=1-h,
                                                 fraction_le=np.mean(c<=h))
                                       for name,(d,h) in zip(names,y[:6],strict=True)})
        q = profiles["q"][radius]
        other = profiles[inputs[1]][radius]
        if numerical:
            change = np.abs(q-other)
            entry["max_abs_change_delta_C"] = change.max(axis=0).tolist()
            entry["sign_changes_physical"] = int(((q[:,1]>1)!=(other[:,1]>1)).sum())
            for label,idx in populations.items():
                u,v = q[idx,1],other[idx,1]
                entry[label] = dict(n=len(u),reference_contracting=int((u>1).sum()),
                                    comparison_contracting=int((v>1).sum()),
                                    sign_changes=int(((u>1)!=(v>1)).sum()),
                                    rms_C_difference=np.sqrt(np.mean((u-v)**2)))
        else:
            for label,idx in populations.items():
                u,v = q[idx,1],other[idx,1]
                entry[label] = dict(n=len(u),q_contracting=int((u>1).sum()),l_contracting=int((v>1).sum()),
                                    both_contracting=int(((u>1)&(v>1)).sum()),
                                    both_inflow=int(((u>0)&(v>0)).sum()),
                                    correlation=np.corrcoef(u,v)[0,1],
                                    q_max=u.max(),l_max=v.max())
    print(json.dumps(out,indent=2,allow_nan=False))
