"""Where does the gas initially in the padded G451 mask go? No tracer threshold."""
import json
from pathlib import Path
import sys

import h5py
import numpy as np

from lcdm_g205_spatial_refinement_z49 import CHILD_BITS, grid_parent_coordinates, cell_keys
from lcdm_g434_trace_density import grid
from ramses_snapshot_units import physical_units

N = 256
BOX = 25.0


class Mass:
    def __init__(self):
        self.field = np.zeros(N**3)
        self.xyz = np.zeros(3)
        self.squared = 0.
        self.delta = 0.
        self.above = 0.
        self.outside = 0.
        self.negative = 0.

    def add(self, pos, level, tag, delta):
        # Cell-centred quadrature for the dipole. The second moment includes
        # the within-cell variance of uniform mass in a cube.
        w = tag/8.**level
        self.negative -= w[w<0].sum()
        x = (pos+.5)/2**level-.5
        self.outside += np.abs(w[np.max(np.abs(x),axis=1)>.25]).sum()
        self.xyz += w@x
        self.squared += w@np.sum(x*x,axis=1)+w.sum()*.25/4**level
        self.delta += w@delta
        self.above += w[delta>0].sum()
        np.add.at(self.field,cell_keys(pos >> (level-8),N),w)

    def finish(self, m, a, expected):
        total = self.field.sum()
        np.testing.assert_allclose(total, expected, rtol=1.e-10, atol=0)
        assert max(self.negative,self.outside) < 1.e-12*total
        centre = self.xyz/total
        radius = BOX*np.sqrt(self.squared/total-centre@centre)
        self.field /= total
        self.row = dict(model=m, aexp=a, redshift=1/a-1, tracer_mass_code=total,
                        centre_cMpc_h=(BOX*(centre+.5)).tolist(), rms_cMpc_h=radius,
                        rms_proper_kpc=radius*1000*a/.6736, mean_delta=self.delta/total,
                        above_mean_fraction=self.above/total,
                        outside_half_box=self.outside/total, negative_fraction=self.negative/total)
        return self


def initial(stage, m, factory=Mass):
    om = .315 if m == "l" else .0493017
    directory = stage/m/"ic12"
    mask, offset = grid(directory/"ic_refmap",99,omega_m=om)
    field, origin = grid(directory/"ic_deltab",99,omega_m=om)
    np.testing.assert_array_equal(offset,origin)
    assert mask.shape == field.shape
    result = factory()
    for z,plane in enumerate(mask):
        assert np.all((plane==0)|(plane==1))
        y,x = np.nonzero(plane)
        if x.size:
            pos = np.column_stack([x,y,np.full(x.size,z)])+offset
            delta = field[z,y,x].astype(float)
            assert (delta>-.9).all()
            result.add(pos,12,(1+delta)*(.0493017/om),delta)
    return result, mask, offset


def evolved(path,m, factory=Mass):
    summary = json.loads((path.parents[1]/"summary.json").read_text())
    assert summary["model"] == m and summary["checkpoint_bytes"] == path.stat().st_size
    assert not any(summary[k] for k in ("cumulative_births","active_stars","sinks"))
    result = factory()
    count = 0
    with h5py.File(path) as f:
        h = f["header"].attrs
        a,h0,om,ob,width = [h[k].item() for k in ("aexp","h0","omega_m","omega_b","boxlen_ini")]
        physical_units(path,a,width,h0,om)
        assert h["levelmin"].item()==8 and h["nstep_coarse"].item()==summary["step"]
        np.testing.assert_allclose(a,summary["aexp"],rtol=1.e-12,atol=0)
        np.testing.assert_allclose([h0,om,ob,width],[67.36,.315 if m=="l" else .0493017,.0493017,BOX],rtol=1.e-6)
        for level in range(8,21):
            key = f"level_{level}"
            if key not in f["hydro"]:
                continue
            mesh, gas = f["amr"][key], f["hydro"][key]
            for i in range(0,len(mesh["xg_1"]),32768):
                sl = slice(i*8,(i+32768)*8)
                leaves = mesh["son_flag"][sl]==0
                count += int(leaves.sum())
                tag = gas["uold_18" if m=="l" else "uold_19"][sl]
                ix = np.flatnonzero(leaves & (tag!=0))
                if not ix.size:
                    continue
                xyz = np.column_stack([mesh[f"xg_{n}"][i:i+32768] for n in (1,2,3)])
                pos = 2*grid_parent_coordinates(xyz,level)[ix//8]+CHILD_BITS[ix%8]
                rho = gas["uold_1"][sl][ix]
                assert np.all((rho>0)&(tag[ix]<=rho*(1+1.e-7))&(tag[ix]>=-1.e-7*rho))
                result.add(pos,level,tag[ix],rho*(om/ob)-1)
    assert count == summary["leaves"]
    return result.finish(m,a,summary["tagged_mass_box"])


def pair(data, start):
    for m,d in data.items():
        r,ref = d.row,start[m].row
        r["centre_shift_ckpc_h"] = 1000*np.linalg.norm(np.array(r["centre_cMpc_h"])-ref["centre_cMpc_h"])
        r["comoving_radius_change"] = r["rms_cMpc_h"]/ref["rms_cMpc_h"]-1
        if d is not start[m]:
            np.testing.assert_allclose(r["tracer_mass_code"],ref["tracer_mass_code"],rtol=1.e-6,atol=0)
    out = dict(models={m:d.row for m,d in data.items()})
    if "l" in data:
        x,y = data["l"],data["q"]
        np.testing.assert_allclose(x.row["aexp"],y.row["aexp"],rtol=1.e-11,atol=0)
        out["overlap"] = np.minimum(x.field,y.field).sum()
        out["ranked_overlap"] = np.minimum(np.sort(x.field),np.sort(y.field)).sum()
        assert out["overlap"] <= out["ranked_overlap"]+1.e-12 <= 1+2.e-12
    return out


def main(stage):
    rows = [line.split() for line in Path("snapshots.txt").read_text().splitlines()]
    start = {}
    for m, path in zip("lq",rows[0][1:],strict=True):
        raw,mask,off = initial(stage,m)
        if m=="l":
            ref,offset = mask,off
        else:
            np.testing.assert_array_equal(off,offset)
            assert mask.shape==ref.shape and all(np.array_equal(x,y) for x,y in zip(mask,ref,strict=True))
        known = json.loads((Path(path).parents[1]/"initial.json").read_text())["tagged_gas"]
        assert known["cells"]==30902928 and known["floored_cells"]==0
        start[m] = raw.finish(m,.01,known["expected_mass_box"])
    result = dict(initial=pair(start,start))
    for name,l,q in rows:
        data = {"q":evolved(Path(q),"q")}
        if l != "q_only":
            data["l"] = evolved(Path(l),"l")
        result[name] = pair(data,start)
        print(name,result[name],flush=True)
        del data
    control = json.loads(Path("reference.json").read_text())
    entry = result["epoch"]["models"]["q"]
    np.testing.assert_allclose(entry["mean_delta"],control["tagged_mean_delta"],rtol=1.e-10,atol=0)
    np.testing.assert_allclose(entry["above_mean_fraction"],control["tagged_mass_fraction_above_mean"],rtol=1.e-10,atol=1.e-22)
    Path("history.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
