"""Specific angular momentum of the initial passively marked gas in three zoom regions."""
import csv
import json
from pathlib import Path

import numpy as np

from lcdm_g434_trace_density import grid

RUNS = Path("/gpfs/kjhan/RAR_QUMOND/runs")
FIRST = {("g434","original"):(1802013,1802014), ("g451","original"):(1801736,1801737),
         ("g451","compact"):(1802605,1802604), ("g470","original"):(1801837,1801838)}


class GasMoment:
    """Combine disjoint pieces, including the orbital moment about their common centre."""
    def __init__(self):
        self.mass = 0.
        self.count = 0
        self.centre = np.zeros(3)
        self.bulk = np.zeros(3)
        self.angular = np.zeros(3)

    def add(self, w, r, v):
        if not w.size:
            return
        assert np.all(np.isfinite(w)) and np.all(w>0)
        m = w.sum()
        pos = w @ r / m
        vel = w @ v / m
        offset = pos - self.centre
        drift = vel - self.bulk
        total = self.mass + m
        self.angular += w @ np.cross(r-pos, v-vel) + self.mass*m/total*np.cross(offset,drift)
        self.centre += m/total*offset
        self.bulk += m/total*drift
        self.count += w.size
        self.mass = total

    def specific(self):
        return self.angular/self.mass


def angle(u,v):
    assert np.linalg.norm(u)*np.linalg.norm(v)>0
    return float(np.degrees(np.arctan2(np.linalg.norm(np.cross(u,v)),u@v)))


def initial(row, reference):
    group, model, mask = (row[k] for k in ("group","model","mask"))
    report = json.loads(Path(group+".json").read_text())
    seed = Path(report["seed"])
    points = np.floor(256*np.loadtxt(seed/"points.txt")).astype(int)
    parents = (points+report["shift_xyz"])%256
    trace = np.zeros((256,)*3,dtype=bool)
    trace[tuple(parents.T)] = True
    i = 0 if model=="l" else 1
    folder = RUNS/f"{group}_first_{model}_{FIRST[group,mask][i]}/ic12"
    omega = .315 if model=="l" else .0493017
    tag, origin = grid(folder/"ic_refmap",99,12,omega_m=omega)
    assert max(tag.shape)<2048
    fields=[]
    for name in ("ic_deltab","ic_velbx","ic_velby","ic_velbz"):
        path = folder/name
        assert path.samefile(seed/model/"ics/level_012"/name)
        a, start = grid(path,99,12,omega_m=omega)
        assert a.shape == tag.shape and np.array_equal(start,origin)
        fields.append(a)
    full, selected = GasMoment(), GasMoment()
    dx = 25000/(.6736*100*4096)
    for z,plane in enumerate(tag):
        assert np.all((plane==1)|(plane==0))
        y,x = np.nonzero(plane)
        if not x.size:
            continue
        indices=np.column_stack((x,y,np.full_like(x,z)))+origin
        keep = trace[tuple((indices//16).T)]
        w = 1.+fields[0][z,y,x].astype(float)
        assert np.min(w)>=.1
        pos = (indices+.5)*dx
        vel = np.column_stack([field[z,y,x] for field in fields[1:]]).astype(float)
        full.add(w,pos,vel)
        selected.add(w[keep],pos[keep],vel[keep])
    for acc,prefix,count in [(full,"total_tag","marked"),(selected,"trace","trace")]:
        assert acc.count==int(row[count+"_cells"])
        np.testing.assert_allclose(acc.mass*(.0493017/omega)/8**12,
                                   float(row[prefix+"_mass_box"]), rtol=1.e-12, atol=0)
    expected = reference[group]["12"]["lcdm" if i==0 else "qumond"]["j_xyz_kpc_kms"]
    np.testing.assert_allclose(selected.specific(),expected,rtol=1.e-8,atol=1.e-11)
    jt,js = full.specific(),selected.specific()
    return dict(group=group,mask=mask,model=model,tag_j_kpc_kms=float(np.linalg.norm(jt)),
                trace_j_kpc_kms=float(np.linalg.norm(js)),tag_to_trace=float(np.linalg.norm(jt)/np.linalg.norm(js)),
                angle_deg=angle(jt,js),tag_j_xyz=jt.tolist(), trace_j_xyz=js.tolist(),
                tag_centre_proper_kpc=full.centre.tolist(), tag_bulk_kms=full.bulk.tolist())


if __name__=="__main__":
    ref=json.loads(Path("reference.json").read_text())
    with open("fractions.csv") as stream:
        rows=[initial(row,ref) for row in csv.DictReader(stream)]
    assert len(rows)==8
    print(json.dumps(rows,allow_nan=False,indent=2))
