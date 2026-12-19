"""Mass-weighted local peculiar kinetic energy and instantaneous gravitational power."""
import json
import sys
from pathlib import Path

import h5py
import numpy as np
from lcdm_g205_spatial_refinement_z49 import CHILD_BITS, grid_parent_coordinates
from ramses_snapshot_units import M_PER_KPC, physical_units


def fields(label, number, step, level=14, root=None):
    assert level in (13, 14)
    size = 2**(level-7)
    path = Path(root or label, f"output_{number:05d}", f"data_{number:05d}.h5")
    cube = np.full((size, size, size, 7), np.nan)
    with h5py.File(path) as h:
        attr = lambda k: np.asarray(h["header"].attrs[k]).item()
        a, om = attr("aexp"), attr("omega_m")
        np.testing.assert_allclose(om, .315 if label == "l" else .0493017, rtol=1e-7)
        if label != "l":
            assert attr("nstep_coarse") == attr("qumond_source_generation") == step
        units = physical_units(path, a, attr("boxlen_ini"), attr("h0"), om)
        amr, u, g = [h[k + f"/level_{level}"] for k in ("amr", "hydro", "gravity")]
        parent = grid_parent_coordinates(np.column_stack([amr[f"xg_{i}"][:] for i in (1,2,3)]), level)
        for start in range(0, len(parent), 65536):
            sl = slice(8*start, 8*(start+65536))
            i = np.flatnonzero(amr["son_flag"][sl] == 0)
            xyz = 2*parent[start+i//8] + CHILD_BITS[i%8] - 8160*size//128
            keep = np.all((xyz >= 0) & (xyz < size), axis=1)
            if not keep.any():
                continue
            i, pos = i[keep], tuple(xyz[keep].T)
            assert np.unique(np.ravel_multi_index(pos, cube.shape[:3])).size == len(i)
            assert np.isnan(cube[pos]).all()
            rho = u["uold_1"][sl][i]
            assert (rho > 0).all() and (u["uold_18" if label=="l" else "uold_19"][sl][i] > .5*rho).all()
            cube[pos] = np.column_stack([rho] + [u[f"uold_{j}"][sl][i]/rho for j in (2,3,4)]
                                        + [g[f"f_{j}"][sl][i] for j in (1,2,3)])
    assert np.isfinite(cube).all()
    velocity = units.box_kpc*M_PER_KPC/units.time_seconds
    cube[...,1:4] *= velocity
    cube[...,4:] *= velocity/units.time_seconds
    return cube, a, units.box_kpc/2**level


def measure(cube, width):
    n = len(cube)//width
    blocks = cube.reshape(n,width,n,width,n,width,7).transpose(0,2,4,1,3,5,6).reshape(n**3,-1,7)
    w = blocks[:,:,0]
    w = w/w.sum()
    mass = w.sum(1)
    v, g = blocks[:,:,1:4], blocks[:,:,4:]
    def mean(x):
        return np.einsum("ij,ijk->ik",w,x)/mass[:,None]
    def dot(x,y):
        return np.einsum("ij,ijk,ijk->",w,x,y).item()
    vm, gm = mean(v), mean(g)
    dv, dg = v-vm[:,None,:], g-gm[:,None,:]
    vv, gg, vg = dot(dv,dv), dot(dg,dg), dot(dv,dg)
    bulk = np.sum(mass[:,None]*vm*gm)
    np.testing.assert_allclose(vg+bulk, dot(v,g), rtol=1e-10, atol=1e-12*np.sqrt(dot(v,v)*dot(g,g)))
    np.testing.assert_allclose(vv+np.sum(mass[:,None]*vm**2),dot(v,v),rtol=1e-10,atol=0)
    assert vv > 0 and gg > 0 and abs(vg) <= (1+1e-12)*np.sqrt(vv*gg)
    # Project each three-component field onto the same mass-weighted
    # Cartesian gradient basis. Form residuals explicitly to avoid subtracting
    # nearly equal powers in smooth fields.
    xyz = np.indices((width,)*3,dtype=float).reshape(3,-1).T / width
    x = xyz[None,:,:] - (w @ xyz / mass[:,None])[:,None,:]
    xtw = (x*w[:,:,None]).transpose(0,2,1)
    gram = xtw @ x
    def trend(y):
        return x @ np.linalg.solve(gram, xtw @ y)
    vt, gt = trend(dv), trend(dg)
    vr, gr = dv-vt, dg-gt
    rr, ss, rs = dot(vr,vr), dot(gr,gr), dot(vr,gr)
    gradient = dot(vt,gt)
    np.testing.assert_allclose([dot(vt,vt)+rr, dot(gt,gt)+ss], [vv,gg], rtol=1e-10, atol=0)
    np.testing.assert_allclose(gradient+rs, vg, atol=1e-10*np.sqrt(vv*gg),rtol=0)
    assert abs(rs) <= (1+1e-12)*np.sqrt(rr*ss)
    return dict(gradient_W_kg=gradient, residual_W_kg=rs, residual_rms_kms=np.sqrt(rr)/1000,
                residual_rms_ms2=np.sqrt(ss), internal_rms_kms=np.sqrt(vv)/1000, internal_rms_ms2=np.sqrt(gg),
                internal_W_kg=vg, bulk_W_kg=bulk, total_W_kg=dot(v,g), alignment=vg/np.sqrt(vv*gg))


def control():
    test = np.ones((8,8,8,7))
    test[...,0] += np.indices((8,8,8))[0] % 2
    test[...,1:4] = np.moveaxis(np.indices((8,8,8)),0,-1)
    test[...,4:] = -2*test[...,1:4]
    first = measure(test,4)
    np.testing.assert_allclose([first["alignment"],first["internal_W_kg"]],[-1,-2*(3*1.25-1/36)])
    np.testing.assert_allclose(first["residual_W_kg"], 0, atol=1e-24)
    # With uniform weights the centred quadratic is orthogonal to all linear terms.
    curved = test.copy()
    curved[...,0] = 1
    q = (np.indices((8,8,8))[0] % 4 - 1.5)**2 - 1.25
    curved[...,1] += q
    curved[...,4] += 3*q
    np.testing.assert_allclose(measure(curved,4)["residual_W_kg"],3,rtol=1e-12)
    test[...,1:4] += 12
    test[...,4:] -= 31
    second = measure(test,4)
    for key in ("internal_rms_kms","internal_rms_ms2","internal_W_kg","alignment"):
        np.testing.assert_allclose(first[key], second[key], rtol=1e-12, atol=0)


if __name__ == "__main__":
    control()
    mode = sys.argv[1]
    assert mode in ("pilot","early","segment")
    segment = mode == "segment"
    results = {}
    for label in ("ql" if segment else "qnl"):
        cube,a,dx = fields(label, 2 if segment and label=="q" else 1,160 if segment else 8)
        if label == "q":
            epoch, cell = a,dx
        np.testing.assert_allclose([a,dx],[epoch if segment else .01007596192292711,cell],rtol=1e-9,atol=0)
        results[label] = {width:measure(cube,width) for width in (4,8,16,32,64,128)}
        del cube
    print(json.dumps(dict(mode=mode,a=epoch,cell_kpc=cell,width_units="L14 cells",
                          scope="Instantaneous peculiar velocity and gravity covariance, not integrated work or binding.",
                          branches=results),indent=2,allow_nan=False))
