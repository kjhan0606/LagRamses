"""Compare gas and acceleration along the same outward normals in four histories."""
import json
from pathlib import Path
import sys

import h5py
import numpy as np

from g434_faces import profile
from g434_matched_thermal import CHILD_BITS, CHUNK, N, grid_parent_coordinates
from ramses_snapshot_units import physical_units, M_PER_KPC


def sample(path, xyz, normal, expected):
    # Restrict only the parent cells touched by these stencils.
    keys, inverse = np.unique(np.ravel_multi_index(xyz.transpose(2,0,1), (N,)*3).ravel(),
                              return_inverse=True)
    lookup = np.full(N**3,-1,dtype=np.int32)
    lookup[keys] = np.arange(len(keys))
    totals = np.zeros((9,len(keys)))
    with h5py.File(path) as snap:
        attrs = snap["header"].attrs
        for k in ("aexp","omega_b","omega_m","h0","boxlen_ini"):
            np.testing.assert_allclose(attrs[k].item(),expected[k],rtol=1e-10,atol=0)
        assert attrs["levelmin"].item() == 8 and attrs["nboundary"].item() == 0
        gamma = attrs["gamma"].item()
        np.testing.assert_allclose(gamma, 5/3, rtol=1e-13)
        units = physical_units(path, *(attrs[k].item() for k in ("aexp","boxlen_ini","h0","omega_m")))
        assert Path(units.source).is_file()
        for level in range(8,int(attrs["nlevelmax"].item())+1):
            name = f"level_{level}"
            if name not in snap["amr"]:
                continue
            mesh = snap["amr"][name]
            count = len(mesh["xg_1"])
            if not count:
                continue
            arrays = [snap["hydro"][name][f"uold_{i}"] for i in range(1,6)]
            arrays.extend(snap["gravity"][name][f"f_{i}"] for i in range(1,4))
            for i in range(0,count,CHUNK):
                end = min(i+CHUNK,count)
                sl = slice(i*8,end*8)
                pos = np.column_stack([mesh[f"xg_{k}"][i:end] for k in (1,2,3)])
                parent = grid_parent_coordinates(pos, level)
                g,c = np.nonzero(mesh["son_flag"][sl].reshape(-1,8)==0)
                cell = (2*parent[g]+CHILD_BITS[c]) >> (level-8)
                idx = lookup[np.ravel_multi_index(cell.T,(N,)*3)]
                use = idx >= 0
                if not use.any():
                    continue
                take = g[use]*8+c[use]
                vals = np.array([f[sl][take] for f in arrays],dtype=float)
                rho = vals[0]
                assert (rho>0).all() and np.isfinite(vals).all()
                vals[4] = (gamma-1)*(vals[4]-.5*np.sum(vals[1:4]**2,axis=0)/rho)
                assert (vals[4]>0).all()
                vals[5:] *= rho
                weight = 8.**(8-level)
                np.add.at(totals[8],idx[use],weight)
                for dest,v in zip(totals[:8],vals,strict=True):
                    np.add.at(dest,idx[use],v*weight)
    np.testing.assert_array_equal(totals[8],1.)
    values = totals[:,inverse].reshape(9,len(xyz),4)
    rho = values[0]
    speed = units.box_kpc*M_PER_KPC/units.time_seconds
    def project(v):
        return np.einsum("ijk,ji->jk",v,normal)/rho
    return dict(density=rho/expected["gas_mass_code"]-1,
                velocity_ms=project(values[1:4])*speed,
                acceleration_ms2=project(values[5:8])*speed/units.time_seconds,
                pressure_over_mean_density=values[4]*speed**2/expected["gas_mass_code"])


def excess(x):
    d = np.diff(x,axis=1)
    return d[:,1]-.5*(d[:,0]+d[:,2])


def cosine(a,b):
    return np.dot(a,b)/(np.linalg.norm(a)*np.linalg.norm(b))


def main():
    ref = json.loads(Path("baseline.json").read_text())
    data = np.load("stencils.npz",allow_pickle=False)
    xyz = data["xyz"].astype(int)
    step = (np.diff(xyz,axis=1)+N//2)%N-N//2
    normal = step[:,1,:]
    assert (step == normal[:,None,:]).all() and (np.abs(normal).sum(axis=1)==1).all()
    histories = {}
    for i,name in enumerate(("Q_zoom","N_zoom","Q_uniform","N_uniform")):
        model = name[0]
        pair = [sample(Path(sys.argv[1+2*i+j]),xyz,normal,ref[model][epoch])
                for j,epoch in enumerate(("start","end"))]
        history = {f"{epoch}_{key}":x for epoch,fields in zip(("start","end"),pair)
                   for key,x in fields.items()}
        history["change"] = pair[1]["density"]-pair[0]["density"]
        if name.endswith("zoom"):
            np.testing.assert_allclose(history["change"],data[model],atol=2e-14,rtol=1e-9)
        histories[name] = history
    out = {}
    for model in ("Q","N"):
        z,u = (histories[model+"_"+key] for key in ("zoom","uniform"))
        mesh = {k:z[k]-u[k] for k in z}
        signal = excess(mesh["change"])
        out[model] = {label:{k:profile(v) for k,v in series.items()}
                      for label,series in (("zoom",z),("uniform",u),("mesh",mesh))}
        out[model]["alignment"] = {k:dict(with_excess=cosine(signal,excess(mesh[k])),
                                       with_uniform_central=cosine(signal,u[k][:,1:3].mean(axis=1)))
                                  for k in mesh if k != "change"}
    print(json.dumps(out,indent=2,allow_nan=False))


if __name__ == "__main__":
    main()
