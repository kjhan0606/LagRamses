"""Evaluate the zoom face measurements at the same positions in both uniform runs."""
import json
from pathlib import Path
import sys
import numpy as np

from g434_faces import profile, snapshot_density
from g434_quad import timings


def compare(z,u):
    # Subtract a local linear interpolation of the two adjacent first differences.
    def excess(x):
        d = np.diff(x,axis=1)
        return d[:,1]-.5*(d[:,0]+d[:,2])
    a,b = excess(z),excess(u)
    return dict(uniform=profile(u), zoom=profile(z), residual=profile(z-u),
                residual_over_zoom=np.linalg.norm(a-b)/np.linalg.norm(a),
                cosine=np.dot(a,b)/(np.linalg.norm(a)*np.linalg.norm(b)))


np.testing.assert_allclose(timings("Q"), timings("N"), atol=1e-11, rtol=0)
ref = json.loads(Path("baseline.json").read_text())
sample = np.load("stencils.npz",allow_pickle=False)
xyz = sample["xyz"]
prior = json.loads(Path("zoom.json").read_text())
assert xyz.shape == (prior["stencils"],4,3)
results = {}
changes = {}
for i, model in enumerate(("Q","N")):
    points = []
    for j, epoch in enumerate(("start","end")):
        field, h = snapshot_density(sys.argv[1+2*i+j])
        for key, value in ref[model][epoch].items():
            np.testing.assert_allclose(h[key],value,rtol=1e-10,atol=0)
        points.append(field[tuple(xyz.transpose(2,0,1))])
    changes[model] = points[1]-points[0]
    results[model] = compare(sample[model],changes[model])
results["difference"] = compare(sample["Q"]-sample["N"],changes["Q"]-changes["N"])
for name, result in results.items():
    for key, value in result["zoom"].items():
        np.testing.assert_allclose(value, prior[name][key], rtol=1e-10, atol=1e-17)
print(json.dumps(results,indent=2,allow_nan=False))
