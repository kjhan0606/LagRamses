"""How much of the difference from LCDM closes when only gas gravity changes?"""
import csv
import json
from pathlib import Path
import numpy as np

import peak_parent_spectra as ps
from g434_matched_density import snapshot_density
from peak_reference_aperture_evolution import rows, stencil, average


def write(name, data):
    with open(name+".csv", "x", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=data[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(data)


def measure(q, n, l, weight):
    def dot(a, b):
        return float(weight @ (a*b.conj()).real)

    def norm(a):
        return np.sqrt(dot(a, a))

    # Project Q-N on the original L-N difference. Penalize changes orthogonal
    # to this difference when computing the actual reduction in squared error.
    gap, shift = l-n, q-n
    projection = dot(shift, gap)/dot(gap, gap)
    off_axis = norm(shift-projection*gap)/norm(gap)
    gain = 1 - (norm(l-q)/norm(gap))**2
    np.testing.assert_allclose(gain, 2*projection-projection**2-off_axis**2, atol=1.e-12)
    return dict(q=norm(q), n=norm(n), l=norm(l), q_n=norm(shift), l_n=norm(gap), l_q=norm(l-q),
                r_qn=dot(q,n)/norm(q)/norm(n), projection=projection, off_axis=off_axis, gain=gain)


test = np.array([1+2j, -1j])
other = np.array([1-2j, 2j])
for trial, target in [(test, 0.), (other, 1.), (2*test-other, -3.)]:
    np.testing.assert_allclose(measure(trial, test, other, np.array([1.,2.]))["gain"], target)

replay = Path("mode.txt").read_text().strip() == "replay"
old = list(csv.DictReader(open("modes.csv")))
previous = list(csv.DictReader(open("apertures.csv")))
pilot = rows("pilot.tsv")
points = np.array([[int(r["i"+a]) for a in "xyz"] for r in pilot])
assert len(pilot)==6
select = ps.modes < 32**2
n2, weights = ps.modes[select], ps.weights[select]
modes, local = {}, {}
for model in ("q","n","l"):
    path = Path(model)
    info = json.loads((path/"summary.json").read_text())
    np.testing.assert_allclose(info["aexp"], .02000715729523397, rtol=1e-10)
    np.testing.assert_allclose(info["saved"]["omega_m"], .315 if model=="l" else .0493017, rtol=1e-6)
    fields, _ = ps.final(path, info)
    modes[model] = [x[select] for x in fields[:2]]
    del fields
    delta, meta = snapshot_density(path/"output_00001/data_00001.h5")
    assert meta == info["saved"]
    inner, outer = [average([delta],points,stencil(r)).ravel() for r in (2,4)]
    del delta
    local[model] = inner-(257*outer-33*inner)/224
    if model!="n":
        for radius, values in ((2,inner),(4,outer)):
            lookup = {r["site"]:float(r["final_delta"]) for r in previous
                      if r["model"]==model and int(r["radius_cells"])==radius}
            np.testing.assert_allclose(values, [lookup[r["sample_signs"]] for r in pilot], atol=1e-14, rtol=1e-10)

result = []
for j, field in enumerate(("delta","compression")):
    for left, right in ((1,4),(4,8),(8,16),(16,32),(1,32)):
        mask = (n2>=left**2)&(n2<right**2)
        values = measure(*(modes[m][j][mask] for m in ("q","n","l")), weights[mask])
        if replay:
            assert values["q_n"]==values["gain"]==0
        for model in ("q","l"):
            ref, = [r for r in old if r["model"]==model and r["field"]==field and r["epoch"]=="1"
                    and int(r["n_min"])==left and int(r["n_stop"])==right]
            np.testing.assert_allclose(values[model],float(ref["rms"]),rtol=1e-10,atol=0.)
            if model=="q":
                values["baryon_gr"] = float(ref["gr_rms"])
        assert np.isfinite(list(values.values())).all()
        result.append(dict(field=field, n_min=left, n_stop=right, **values))
write("bands",result)

sites = []
for i, row in enumerate(pilot):
    q,n,l = (local[m][i] for m in ("q","n","l"))
    if replay:
        assert q==n
    assert np.isfinite([q,n,l]).all()
    sites.append(dict(site=row["sample_signs"], q=q, n=n, l=l, q_minus_n=q-n,
                      l_minus_n=l-n, l_minus_q=l-q, reduction=abs(l-n)-abs(l-q)))
write("sites", sites)
