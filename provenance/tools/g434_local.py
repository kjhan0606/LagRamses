"""Locate the replayed energy minimum in the saved AMR hierarchy and follow its trajectory."""
import csv
import json
from pathlib import Path
import sys

import h5py
import numpy as np

sys.path.insert(0, ".")
from g434_qwork import parse
from lcdm_g205_spatial_refinement_z49 import grid_parent_coordinates, CHILD_BITS

def write_csv(name, rows):
    with open(name, 'x') as dest:
        f = csv.DictWriter(dest, fieldnames=list(rows[0]), lineterminator="\n")
        f.writeheader()
        f.writerows(rows)

event, = json.loads(Path("observed.json").read_text())["alerts"]
rows = [parse(line) for line in Path("rank_1.log").read_text().splitlines()
        if line.startswith("G434_QWORK_V1") and line.split()[2] == "12"]
assert [r["step"] for r in rows] == [276,277,278,279] and rows[-1] == event
assert all(r["cell"] == event["cell"] == r["post_min_cell"] and
           r["xyz"] == event["xyz"] and r["rank"] == 2 for r in rows)
center = np.floor(np.array(event["xyz"])*4096).astype(int)
np.testing.assert_array_equal((center+.5)/4096,event["xyz"])
# Measure at native resolution. A level-13 lattice only marks coverage.
low = 2*(center-3)
high = 2*(center+4)
shape = tuple(high-low)
owner = np.full(shape,-1,int)
cells = []
capture = len(sys.argv) == 3 and sys.argv[2] == "--capture"
stencil = {}
with h5py.File(sys.argv[1],"r") as h:
    header = h["header"].attrs
    assert header["nstep_coarse"].item()==276 and header["boxlen"].item()==1
    gamma = header["gamma"].item()
    assert header["nlevelmax"].item()==13 and header["levelmin"].item()==8
    for lev in range(8,14):
        key = "level_"+str(lev)
        if key not in h["amr"]:
            continue
        amr, hydro = h["amr"][key],h["hydro"][key]
        dx = 2**(13-lev)
        for offset in range(0,len(amr["xg_1"]),131072):
            sl = slice(offset,offset+131072)
            pos = np.column_stack([amr["xg_"+str(axis)][sl] for axis in (1,2,3)])
            base = 2*dx*grid_parent_coordinates(pos,lev)
            near = np.flatnonzero(((base<high)&(base+2*dx>low)).all(axis=1))
            if not len(near):
                continue
            corners = (base[near,None,:]+dx*CHILD_BITS).reshape(-1,3)
            ids = ((offset+near[:,None])*8+np.arange(8)).ravel()
            ok = ((corners<high)&(corners+dx>low)).all(axis=1)
            ids,corners = ids[ok],corners[ok]
            leaves = amr["son_flag"][ids]==0
            ids,corners = ids[leaves],corners[leaves]
            if not len(ids):
                continue
            states = np.column_stack([hydro["uold_"+str(i)][ids] for i in (1,2,3,4,5,18)])
            if capture and lev == 12:
                grav = h["gravity"][key]
                saved = np.column_stack([hydro[f"uold_{i}"][ids] for i in range(1,19)] +
                                        [grav[f"f_{i}"][ids] for i in range(1,4)])
                for xyz, value in zip(corners, saved, strict=True):
                    stencil[tuple(xyz//2-center)] = value
            for xyz,u in zip(corners,states,strict=True):
                patch = tuple(slice(i,j) for i,j in zip(np.maximum(xyz-low,0),np.minimum(xyz+dx,high)-low))
                assert np.all(owner[patch]==-1)
                owner[patch] = len(cells)
                cells.append((lev,u,xyz))
assert owner.min()>=0
central, = np.unique(owner[6:8,6:8,6:8])
level,initial,origin = cells[central]
assert level==12
np.testing.assert_array_equal(origin,center*2)
np.testing.assert_allclose(initial[:5],rows[0]["old"],rtol=1e-10,atol=1e-25)
def thermal(u):
    return u[4]-.5*np.dot(u[1:4],u[1:4])/u[0]

faces = []
for axis in range(3):
    for side in (-1,1):
        sl = [slice(6,8)]*3
        sl[axis] = 5 if side<0 else 8
        neighbors, area = np.unique(owner[tuple(sl)],return_counts=True)
        assert central not in neighbors and area.sum()==4
        for j,count in zip(neighbors,area,strict=True):
            lev,u,_ = cells[j]
            assert abs(lev-level)<=1 and thermal(u)>0
            faces.append(dict(axis="xyz"[axis],sign=side,level=lev,area_fraction=count/4,
                              density=u[0],internal=thermal(u),tracer=u[5]/u[0],
                              velocity_jump=side*(u[axis+1]/u[0]-initial[axis+1]/initial[0])))
write_csv("faces.csv", faces)
series = []
for j,r in enumerate(rows):
    a,b,c = r["internal"]
    v = np.linalg.norm(r["old"][1:4])/r["old"][0]
    sound = np.sqrt(gamma*(gamma-1)*a/r["old"][0])
    series.append(dict(step=r["step"],before=a,transported=b,after_kick=c,
                       change_in_transport=b-a,change_in_kick=c-b,
                       other_change_to_next=rows[j+1]["internal"][0]-c if j+1<len(rows) else None,
                       mach=v/sound,velocity_crossing_cells=v*r["dt"]*4096))
write_csv("history.csv",series)
levels = np.array([item[0] for item in cells])[owner]
shells = {}
for radius in (1,2,3):
    sl = slice(6-2*radius, 8+2*radius)
    labels, counts = np.unique(levels[sl,sl,sl],return_counts=True)
    shells[radius] = dict(zip(labels.tolist(),counts.tolist(),strict=True))
report = dict(step=276,cell_xyz=center.tolist(),density=initial[0],internal=thermal(initial),
              tracer=initial[5]/initial[0],face_levels=[r["level"] for r in faces],
              shells=shells,
              scope="Coverage counts use level-13 volume units. The neighborhood is measured at step 276 only. Later regrids can change it.")
Path("mesh.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
if capture:
    assert len(stencil) == 343 and np.all(center%2 == 0)
    np.testing.assert_allclose(stencil[0,0,0][18:]*.0425,rows[0]["half_dt_force"],rtol=1e-8,atol=1e-16)
    np.savetxt("stencil.dat", [stencil[i,j,k] for k in range(-2,4)
                              for j in range(-2,4) for i in range(-2,4)])
    np.savetxt("target.dat", [rows[0]["old"],rows[0]["transported"]])
