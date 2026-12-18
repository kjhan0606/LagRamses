"""Compare the raw L14 baryon contrast to early snapshots using a shared acceleration kernel."""
import json
from pathlib import Path
import numpy as np
from peak_gas_window import window, radii, centres
from qumond_peak_zoom_registration import cube

origin = np.array(json.loads(Path("target.json").read_text())["shifted_box"])*16384
np.testing.assert_array_equal(origin,[8224]*3)
report = json.loads(Path("budget.json").read_text())
dx = json.loads(Path("lcdm.json").read_text())["checks"]["14"]["dx_pc"]
norm = np.linalg.norm
data = {}
for model, key in (("l","gas14"),("q","q14")):
    root = Path(model)
    field,h = cube(root/"ic14/ic_deltab")
    delta = field.T
    assert delta.shape == tuple(h[:3]) and np.isfinite(delta).all() and delta.min()>-1
    om = .315 if model=="l" else .0493017
    np.testing.assert_allclose([h[7],h[8],h[10],h[11]],[.01,om,67.36,.0493017],rtol=1e-6)
    x0 = np.array(h[4:7])/h[3]
    np.testing.assert_allclose(x0,np.rint(x0),atol=.002,rtol=0)
    start = (origin-np.rint(x0)).astype(int)
    assert (start>=64).all() and (start+64<=delta.shape).all()
    block = delta[tuple(slice(i-64,i+64) for i in start)].astype(float)
    del delta,field
    fields = dict(tuple(p.strip() for p in line.split("=")) for line in
                  (root/"output_00001/info_00001.txt").read_text().splitlines() if line.count("=")==1)
    a,ob,length,time = [float(fields[k]) for k in ("aexp","omega_b","unit_l","unit_t")]
    np.testing.assert_allclose([a,ob],[report["epoch"],.0493017],rtol=1e-7,atol=0)
    factor = 1.5*ob*a*length/(time**2*100*16384)
    assert np.ceil(1458/dx)+48 <= 64
    initial, _ = window(block,factor,dx,14)
    with np.load(f"{model}.npz",allow_pickle=False) as snapshot:
        np.testing.assert_array_equal(snapshot["centres"],centres)
        np.testing.assert_array_equal(snapshot["radii"],radii)
        data[model] = initial,snapshot[key]
out = {}
for i,r in enumerate(radii):
    row = out[r] = {}
    for model in ("q","l"):
        x,y = [f[:,i] for f in data[model]]
        row[model] = dict(initial_rms=norm(x)/np.sqrt(len(x)),snapshot_rms=norm(y)/np.sqrt(len(y)),
                          change=norm(y-x)/norm(x), cosine=np.vdot(x,y)/norm(x)/norm(y))
    for stage in ("initial_rms","snapshot_rms"):
        row[stage+"_ratio"] = row["q"][stage]/row["l"][stage]
    np.testing.assert_allclose(row["snapshot_rms_ratio"],
        report["inner_pc"][str(r)]["14"]["factors"]["gas_ratio"],atol=0,rtol=1e-12)
print(json.dumps(out,allow_nan=False,indent=2))
