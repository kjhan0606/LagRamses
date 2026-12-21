"""Trace equal-mass LCDM particles back to their undisplaced GRAFIC cells."""
import json
import sys
from pathlib import Path

import h5py
import numpy as np
from lcdm_g434_trace_density import grid

N = 256
COUNT = N**3
CENTRE = np.array([15, 226, 88])


def read(root, initial):
    path = Path(root, "output_00001/data_00001.h5")
    with h5py.File(path, "r") as f:
        attr = lambda k: np.asarray(f["header"].attrs[k]).item()
        epoch = attr("aexp")
        np.testing.assert_allclose(epoch, float(np.float32(.01)) if initial else .10003091600664463,
                                   rtol=1.e-10, atol=0)
        assert attr("nstep_coarse")==0 if initial else 360<=attr("nstep_coarse")<=511
        om, ob = attr("omega_m"), attr("omega_b")
        np.testing.assert_allclose([om, ob, attr("boxlen_ini"), attr("h0")],
                                   [.315, .0493017, 100., 67.36], rtol=1.e-6)
        p = f["particles"]
        ids = p["identity"][:]
        assert ids.shape==(COUNT,) and ids.dtype.kind in "iu"
        ids = ids.astype(np.int64)-1
        assert ids.min()==0 and ids.max()==COUNT-1
        assert (np.bincount(ids)==1).all()
        assert (p["ptypep"][:]==0).all()
        mass = p["mass"][:]
        assert mass.min()==mass.max() and mass[0]>0
        np.testing.assert_allclose(mass[0]*COUNT, 1-ob/om, rtol=1.e-6)
        xyz = np.empty((COUNT,3))
        for i in range(3):
            xyz[ids,i] = p[f"x_{i+1}"][:]*N
        assert np.isfinite(xyz).all() and xyz.min()>=0 and xyz.max()<=N
        return xyz%N, dict(step=int(attr("nstep_coarse")),a=epoch,box=attr("boxlen_ini"),
                           particles=COUNT, particle_mass_box=float(mass[0]))


def periodic(x):
    return (x+N/2)%N-N/2


def origins(x, box):
    fields = []
    for axis in "xyz":
        disp, zero = grid(Path("start/ic8/ic_posc"+axis),99,8,box_mpc_h=100.)
        assert disp.shape==(N,N,N) and not zero.any()
        fields.append((disp.astype(float)/box).astype(np.float32)*N)
    # Reconstruct the exact GRAFIC Lagrangian site by undoing each offset.
    # Keep displaced coordinates distinct from the undisplaced lattice.
    at = np.floor(x).astype(np.int32)
    first = at.copy()
    def delta(indices):
        return np.stack([f[tuple(indices.T[::-1])] for f in fields],axis=1)
    for it in range(8):
        candidate = np.floor(x-delta(at)).astype(np.int32)%N
        if np.array_equal(candidate,at):
            break
        at = candidate
    code = np.ravel_multi_index(at.T,(N,)*3)
    assert np.bincount(code,minlength=COUNT).min()==1
    err = abs(periodic(x-at-.5-delta(at)))
    assert err.max()<1.e-6, err.max()
    wrong = np.count_nonzero(code!=np.arange(COUNT))
    return at,dict(max_error_cells=float(err.max()), iterations=it+1,
                   displaced_out_of_cell=int(np.any(at!=first,axis=1).sum()),
                   id_order_mismatches=int(wrong))


def coverage(cells):
    info = json.loads(Path("coverage.json").read_text())
    assert info["original_xyz"]==CENTRE.tolist() and info["tagged_parents"]==7153
    mask, offset = grid(Path("zoom/l/ics/level_011/ic_refmap"),99,11,box_mpc_h=100.)
    assert (offset%8==0).all() and np.isin(mask,[0,1]).all()
    np.testing.assert_array_equal(offset, info["levels"]["11"]["offset_xyz"])
    nx,ny,nz=mask.shape[::-1]
    # Coverage counts all 512 L11 child sites, before any displacement.
    cube = mask.T.reshape(nx//8,8,ny//8,8,nz//8,8).sum((1,3,5),dtype=np.int16)
    assert int(cube.sum())==6044968
    table = np.zeros((N,)*3,np.int16)
    ix = [(np.arange(n)+lo//8-s)%N for n,lo,s in zip(cube.shape,offset,info["shift_xyz"])]
    table[np.ix_(*ix)] = cube
    return table[tuple(cells.T)]


def d2(x):
    delta = (x.astype(np.int32)-CENTRE.astype(np.int32)+N//2)%N-N//2
    return np.sum(delta*delta,axis=1)


def measure(x, original2, count):
    now = d2(np.floor(x))
    rows = {}
    for r in (0,2,4,12):
        use = now<=r*r
        dist, n = original2[use],count[use]
        record = dict(particles=len(n), from_tag=int((dist<=144).sum()),
                      complete=int((n==512).sum()),partial=int(((n>0)&(n<512)).sum()),
                      outside=int((n==0).sum()))
        assert record["complete"]+record["partial"]+record["outside"]==len(n)
        if len(n):
            record.update(purity=record["from_tag"]/len(n),capture=record["from_tag"]/7153,
                          max_origin_radius=float(np.sqrt(dist.max())),
                          radius_99=float(np.sqrt(np.quantile(dist,.99,method="higher"))))
        rows[r] = record
    return rows


def main(mode):
    assert mode in ("initial","test","parent")
    x, meta = read("start",True)
    cells, checks = origins(x,meta["box"])
    original2 = d2(cells)
    count = coverage(cells)
    tag = original2<=144
    assert tag.sum()==7153 and (count[tag]==512).all()
    report = dict(mode=mode, initial=meta, mapping=checks, initial_apertures=measure(x,original2,count),
                  covered_parents=int((count==512).sum()),partial_parents=int(((count>0)&(count<512)).sum()))
    if mode!="initial":
        old = json.loads(Path("initial.json").read_text())
        assert json.loads(json.dumps(dict(report,mode="initial")))==old
        y, final = read("end",False)
        assert meta["particle_mass_box"]==final["particle_mass_box"]
        move = periodic(y-x)
        dr = np.linalg.norm(move,axis=1)
        # Large or box-scale jumps would indicate a mismatched ID assignment.
        report.update(endpoint=final, max_motion_cells=float(dr.max()),
                      rms_motion_cells=float(np.sqrt(np.mean(dr**2))),
                      aperture=measure(y,original2,count))
        assert dr.max()<N/4
        final_voxel = np.floor(y).astype(np.int32)
        d = d2(final_voxel)
        ii = np.flatnonzero(d<=144)
        table = np.column_stack((ii+1, cells[ii], final_voxel[ii], d[ii], original2[ii], count[ii]))
        assert len(table)==report["aperture"][12]["particles"]
        np.savetxt("origins.csv", table, fmt="%d", delimiter=",", comments="",
                   header="particle_id,ix,iy,iz,fx,fy,fz,final_r2,initial_r2,children_L11")
        readback = np.loadtxt("origins.csv",skiprows=1,delimiter=",",ndmin=2,dtype=np.int64)
        np.testing.assert_array_equal(readback,table)
    print(json.dumps(report,indent=2,allow_nan=False))


if __name__=="__main__":
    main(sys.argv[1])
