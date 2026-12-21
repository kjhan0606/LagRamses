"""Partition a change in relative octet accelerations into orthogonal spatial modes."""
import json
from pathlib import Path
import sys
import numpy as np
from source_method import replay


def measure(change):
    signs = ((np.arange(8)[:,None] >> np.arange(3)) % 2) * 2.0 - 1.0
    np.testing.assert_allclose(change.mean(axis=1),0.,atol=1e-24)
    matrix = np.einsum("ci,ncj->nij",signs,change)/4
    transpose = matrix.swapaxes(1,2)
    trace = matrix.trace(axis1=1,axis2=2)
    isotropic = trace[:,None,None]*np.eye(3)/3
    shear = (matrix+transpose)/2-isotropic
    rotation = (matrix-transpose)/2
    remainder = change-(signs/2)@matrix
    def power(v):
        return np.mean(np.sum(v*v,axis=2),axis=1)
    total = power(change)
    components = {label:(value**2).sum((1,2))/4 for label,value in
                  (("isotropic",isotropic),("symmetric_shear",shear),("antisymmetric",rotation))}
    components["nonlinear_in_position"] = power(remainder)
    np.testing.assert_allclose(sum(components.values()),total,rtol=1e-12,atol=1e-48)
    return total,components,-trace


def main(overlap, source):
    data = replay(overlap)
    old,new,take = data["old"],data["new"],data["take"]
    a = old["internal"](old["forces"]["l"])
    b = new["internal"](new["forces"]["l"][take])
    total,powers,compression = measure(b-a)
    records = json.loads((source/"summary.json").read_text())
    reference = json.loads((overlap/"summary.json").read_text())
    unit = records["coefficient_ms2_per_contrast"]
    result = {}
    for name,sel in data["regions"].items():
        s = records["regions"][name]
        ratio = {k:float(arr[sel].mean()/total[sel].mean()) for k,arr in powers.items()}
        rms = float(np.sqrt(total[sel].mean()))
        np.testing.assert_allclose(rms, reference["overlap"][name]["within_octet"]["l"]["difference"],rtol=1e-12,atol=0)
        tr = compression[sel]/unit
        np.testing.assert_allclose([tr.mean(),tr.std()],
                                   [s["change"]["total_raw"][k] for k in ("mean_compression","rms_compression")],
                                   rtol=1e-10,atol=1e-14)
        np.testing.assert_allclose(sum(ratio.values()),1.,rtol=0,atol=1e-12)
        result[name] = dict(octets=int(sel.sum()), rms_change_ms2=rms, mean_square_fraction=ratio)
    return result


if __name__=="__main__":
    print(json.dumps(main(*(Path(p).resolve(strict=True) for p in sys.argv[1:])),indent=2,allow_nan=False))
