"""Initial gas specific angular momentum in physical kpc km/s."""
import json
from pathlib import Path
import numpy as np
from qumond_peak_zoom_registration import cube, FIELDS

def angle(a, b):
    assert min(np.linalg.norm(a), np.linalg.norm(b)) > 0
    return np.degrees(np.arctan2(np.linalg.norm(np.cross(a,b)),np.dot(a,b)))

def spin(x, v, weights):
    dx = x - np.average(x,axis=0,weights=weights)
    dv = v - np.average(v,axis=0,weights=weights)
    return np.average(np.cross(dx,dv),axis=0,weights=weights)

root = Path("zoom")
info = json.loads((root/"summary.json").read_text())
centre = np.array(info["original_xyz"])+info["shift_xyz"]
def load(path):
    rows = json.loads(Path(path).read_text())
    assert len(rows)==16 and all(a["radius"]==2 for a in rows)
    return {(a["model"],a["level"]):a["j_kpc_kms"] for a in rows}
ref = load("reference.json")
if info["site"] == "l_PP":
    prior = load("pilot.json")
else:
    assert info["site"] == "q_PP" and info["original_xyz"] == [244,168,81]
    prior = None
radius = (33*3/(4*np.pi))**(1/3)
out = {}
for lev in (12,13,14):
    n = 2**(lev-8)
    # A cube of side five parent cells encloses both apertures.
    line = (np.arange(5*n)+.5)/n - 2.5
    xyz = np.stack(np.meshgrid(line,line,line,indexing="ij"),axis=-1)
    block = np.sum(np.rint(xyz)**2,axis=-1)<=4
    sphere = np.sum(xyz**2,axis=-1)<=radius**2
    assert block.sum()==33*n**3
    out[lev] = row = {}
    for m in "ql":
        folder = root/m/f"ics/level_{lev:03d}"
        mask,h = cube(folder/"ic_refmap")
        start = (centre-2)*n-np.rint(np.array(h[4:7])/h[3]).astype(int)
        assert np.all(start>=0) and np.all(start+5*n<=mask.T.shape)
        slab = tuple(slice(i,i+5*n) for i in start)
        assert np.all(mask.T[slab][sphere|block]==1)
        del mask
        data = np.stack([cube(folder/f)[0].T[slab].copy() for f in FIELDS],axis=-1)
        row[m] = entry = {}
        for name,select in (("block",block),("sphere",sphere),("edge10",sphere),("edge20",sphere)):
            x = xyz[select]*(h[3]*h[7]*1000*n)
            gas = data[select].astype(float)
            v = gas[:,1:]
            window = np.ones(len(x))
            if name.startswith("edge"):
                width = int(name[4:])/100
                distance = np.linalg.norm(xyz[select],axis=1)/radius
                window = .5-.5*np.cos(np.pi*np.clip((1-distance)/width,0,1))
            j = spin(x,v,window*(1+gas[:,0]))
            uniform = spin(x,v,window)
            if name=="block":
                np.testing.assert_allclose(j,ref[m,lev],rtol=1e-7,atol=1e-13)
                if prior is not None:
                    entry["calibration_deg"] = angle(j,prior[m,lev])
            item = entry[name] = dict(j=j.tolist(),norm=np.linalg.norm(j),
                uniform=uniform.tolist(),uniform_to_mass=np.linalg.norm(uniform)/np.linalg.norm(j),
                volume_in_parent_cells=window.sum()/n**3)
            if lev>12:
                item["previous_deg"] = angle(j,out[lev-1][m][name]["j"])
        entry["taper_deg"] = angle(entry["edge10"]["j"],entry["edge20"]["j"])
        entry["shape_deg"] = angle(entry["block"]["j"],entry["sphere"]["j"])
    row["between_models_deg"] = {s:angle(row["q"][s]["j"],row["l"][s]["j"]) for s in ("block","sphere","edge10","edge20")}
print(json.dumps(out,indent=2,allow_nan=False))
