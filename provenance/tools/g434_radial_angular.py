"""Test cancellation of potential flow with voxel, radial and smooth windows."""
from pathlib import Path
import json
import sys

import numpy as np

from g434_angular import analyze, check, moments, snapshot
from g434_matched_thermal import measure, N, refmap


def weights(distance2, r):
    s = np.maximum(0, 1-distance2/r**2)
    return {"sphere": (distance2<=r**2).astype(float), "smooth": s**3}


def synthetic():
    # grad(x^3 y) has a zero integrated moment in a continuous radial window.
    # Check both an analytic nonzero rigid rotation and radial quadrature leakage.
    results = []
    for resolution in (8,16,32,64):
        line = (np.arange(2*resolution)+.5)/resolution-1
        pos = np.stack(np.meshgrid(line,line,line,indexing="ij"),axis=-1).reshape(-1,3)
        x,y,z = pos.T
        potential = np.column_stack((3*x*x*y,x**3,np.zeros_like(z)))
        rotation = np.cross([0.,0.,1.],pos)
        row = {}
        for k,w in weights(np.sum(pos*pos,axis=1),1).items():
            rot = analyze(moments(w,pos,rotation))
            np.testing.assert_allclose(rot["j"], [0.,0.,np.average(x*x+y*y,weights=w)], atol=1e-12)
            row[k] = analyze(moments(w,pos,potential))["magnitude"]
        results.append(row)
    assert results[-1]["smooth"] < results[0]["smooth"] and results[-1]["smooth"] < 1e-7
    return results


def evaluate(path, ref, model, stats):
    radii = ref["radii"]
    centre = np.array(ref["centre"])
    dx = stats["physical_box_kpc"]/N
    origin = (centre+.5-N/2)*dx
    # A parent voxel extends sqrt(3)/2 from its centre. Shrink the outer
    # radial window by one cell to keep every sampled direction in the mask.
    safe = {k:min(r,radii["outer"]-1) for k,r in radii.items()}
    keys = ("voxel", "sphere", "smooth")
    sums = {(region,k,w):np.zeros((7,7)) for region in radii for k in keys for w in ("gas","volume")}

    def collect(base, pos, mass, vel, dv):
        delta = pos-origin
        d2 = np.sum((delta/dx)**2,axis=1)
        parent2 = np.sum((base-centre)**2,axis=1)
        for region,r in radii.items():
            use = (d2<=r*r)|(parent2<=r*r)
            if not use.any():
                continue
            factors = weights(d2[use],safe[region])
            factors["voxel"] = (parent2[use]<=r*r).astype(float)
            x, v, m = delta[use], vel[use], mass[use]
            for k,w in factors.items():
                sums[region,k,"gas"] += moments(w*m,x,v)
                sums[region,k,"volume"] += moments(w*dv,x,v)

    snapshot(path,mask,stats,collect=collect)
    result = {}
    for region,r in radii.items():
        result[region] = {}
        for k in keys:
            a = analyze(sums[region,k,"gas"])
            v = analyze(sums[region,k,"volume"])
            vol = sums[region,k,"volume"][0,0]
            if k=="voxel":
                np.testing.assert_allclose(a["j"],ref["details"][model][region]["gas"]["j"],rtol=1e-7,atol=1e-12)
            else:
                # Integral of (1-u^2)^3 over the unit ball relative to its volume.
                expected = (4*np.pi/3)*(safe[region]/N)**3*(16/105 if k=="smooth" else 1)
                np.testing.assert_allclose(vol,expected,rtol=.002,atol=0)
            physical_radius = dx*(r if k=="voxel" else safe[region])
            result[region][k] = dict(j=a["j"], magnitude=a["magnitude"],volume_j=v["j"],
                                      volume_magnitude=v["magnitude"], rms_kms=a["velocity_rms"],
                                      radius_kpc=physical_radius, normalized=a["magnitude"]/(physical_radius*a["velocity_rms"]))
    return result


check()
ref = json.loads(Path("prior.json").read_text())
marker,_ = refmap(Path("mask"))
mask = marker.astype(bool)
checks = synthetic()
models = "QNT" if ref["epoch"]=="24" else "QNL"
result = {}
for model,file in zip(models,sys.argv[2:],strict=True):
    path = Path(file)
    if model in "QL" and models=="QNL":
        stats = json.loads(Path("thermal.json").read_text())["LCDM" if model=="L" else "QUMOND"]
    else:
        stats = measure(path,marker)
    np.testing.assert_allclose(stats["aexp"],ref["aexp"],atol=0,rtol=1e-10)
    result[model] = evaluate(path,ref,model,stats)
    print("verified",model,file,file=sys.stderr,flush=True)
for region in ref["radii"]:
    for k in ("voxel","sphere","smooth"):
        rows = [result[m][region][k] for m in models]
        q,n,t = [np.array(a["j"]) for a in rows]
        print(region,k,*[a["magnitude"] for a in rows],np.linalg.norm(q-t)/np.linalg.norm(q-n),
              rows[0]["normalized"],rows[0]["volume_magnitude"],file=sys.stderr)
print(json.dumps(dict(synthetic=checks,epoch=ref["epoch"],models=result),indent=2,allow_nan=False))
