"""Probe the same Eulerian cell and its neighbours in two completed parents."""
import json
from pathlib import Path
import h5py
import numpy as np
from lcdm_g205_spatial_refinement_z49 import grid_parent_coordinates, CHILD_BITS
from ramses_snapshot_units import physical_units, M_PER_KPC

site=np.array(json.loads(Path("site.json").read_text())["xyz"])
out=dict(site_xyz=site.tolist())
for name in ("n","q") if Path("q").exists() else ("n",):
    root=Path(name)
    report=json.loads((root/"summary.json").read_text())
    assert report["steps"]==621
    path=root/"output_00001/data_00001.h5"
    with h5py.File(path) as h:
        attrs=h["header"].attrs
        a,om,ob,box,h0,gamma=[float(attrs[k].item()) for k in
                            ("aexp","omega_m","omega_b","boxlen_ini","h0","gamma")]
        assert abs(gamma-5/3)<1e-12 and abs(om-ob)<1e-7
        np.testing.assert_allclose(a,.02000715729523397,rtol=1e-10,atol=0)
        assert a==out.setdefault("a",a)
        u=physical_units(path,a,box,h0,om)
        kms=u.box_kpc*M_PER_KPC/u.time_seconds/1000
        grid=h["amr/level_8"]
        gas=h["hydro/level_8"]
        assert not np.any(grid["son_flag"][:])
        parents=grid_parent_coordinates(np.column_stack([grid[f"xg_{i}"][:] for i in (1,2,3)]),8)
        indices=np.ravel_multi_index(parents.T,(128,)*3)
        np.testing.assert_array_equal(np.bincount(indices),np.ones(128**3,dtype=int))
        inverse=np.argsort(indices)
        def offset(x):
            return 8*inverse[np.ravel_multi_index((x//2).T,(128,)*3)]+(x%2)@np.array([1,2,4])
        def xyz(i):
            return 2*parents[i//8]+CHILD_BITS[i%8]
        offsets=np.moveaxis(np.indices((3,)*3),0,-1).reshape(-1,3)-1
        cells=(site+offsets)%256
        idx=offset(cells)
        np.testing.assert_array_equal(xyz(idx),cells)
        center=idx[13]
        rho=gas["uold_1"][:]
        assert rho.size==256**3 and np.min(rho)>0
        speed2=sum((gas[f"uold_{i}"][:]/rho)**2 for i in (2,3,4))
        t=gas["uold_5"][:]-0.5*rho*speed2
        assert np.isfinite(t).all() and t.min()>0
        specific=t/rho*kms**2
        entropy=specific/rho**(gamma-1)
        def evaluate(i):
            return dict(xyz=xyz(i).tolist(),rho=float(rho[i]),speed_kms=float(kms*np.sqrt(speed2[i])),
                        specific_kms2=float(specific[i]),thermal_density_code=float(t[i]),
                        thermal_density_rank=int(1+(t<t[i]).sum()),
                        entropy_proxy_over_median=float(entropy[i]/np.median(entropy)),
                        specific_rank=int(1+(specific<specific[i]).sum()))
        out[name]=dict(target=evaluate(center),minimum_density_of_thermal_energy=evaluate(t.argmin()),
                       minimum_specific=evaluate(specific.argmin()),median_specific_kms2=float(np.median(specific)),
                       neighbour_median_specific_kms2=float(np.median(specific[np.delete(idx,13)])))
print(json.dumps(out,indent=2,allow_nan=False))
