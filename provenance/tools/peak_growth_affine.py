"""Can one affine flow across all 33 parents explain the spatial variance?"""
import json
from pathlib import Path
import numpy as np
from peak_qpp_response import TARGET, data, output, points, centre, size, site

width = 64
u = (np.indices((width,)*3).reshape(3, -1)+.5)/width-.5
p = (points-centre).astype(float)
np.testing.assert_allclose(p.T@p, 26*np.eye(3), atol=0)
np.testing.assert_array_equal(p.sum(axis=0), 0)
variance = (1-width**-2)/12
np.testing.assert_allclose(u@u.T/u.shape[1], variance*np.eye(3), atol=1.e-15)
ratio = 100*(26/33)/(26/33+variance)


def fit(v):
    # One vector intercept and one 3x3 gradient for all cells.
    y = v.reshape(3, 33, -1)
    m = y.mean(axis=2)
    y = y-m.mean(axis=1)[:, None, None]
    m = y.mean(axis=2)
    gp = (m@p)/26
    gu = (y.mean(axis=1)@u.T)/(u.shape[1]*variance)
    g = (26*gp + 33*variance*gu)/(26+33*variance)
    pred = (g@p.T)[:, :, None] + (g@u)[:, None, :]
    residual = y-pred
    power = lambda x: np.sum(x*x)/size
    np.testing.assert_allclose(power(y), power(pred)+power(residual), rtol=1.e-11, atol=0)
    np.testing.assert_allclose(100*np.sum((g@p.T)**2)/33/power(pred), ratio, rtol=1.e-12)
    return dict(total_ms=np.sqrt(power(y)), residual_ms=np.sqrt(power(residual)),
                residual_power_pct=100*power(residual)/power(y),
                measured_between_pct=100*np.sum(m*m)/33/power(y),
                gradient_mismatch=np.linalg.norm(gp-gu)/np.linalg.norm(g),
                divergence_ms_per_parent=np.trace(g), gradient_ms_per_parent=g.tolist()), residual


def main():
    trial = np.array([[1., 2., 0.], [0., -1., 0.], [-3., 0., 4.]])
    test, _ = fit((trial@p.T)[:, :, None]+(trial@u)[:, None, :]+1)
    np.testing.assert_allclose(test["gradient_ms_per_parent"], trial, atol=1.e-12)
    assert test["residual_ms"] < 1.e-12
    record = dict(site=site["site"], expected_between_pct=ratio)
    old = data(Path("old.json"))
    assert old["original_xyz"] == site["original_xyz"]
    for name, a, step, index in [("early", TARGET, 8, 1), ("late", .011699877790578905, 160, 2)]:
        q, n = (output(b, directory=b if step==8 else b+"1", index=i, target=a, step=step)[0][1:4].copy()
                for b, i in zip("qn", (index, 1)))
        row, resid = fit(1000*(q-n))
        ref = old[name]["l14"]
        np.testing.assert_allclose(row["total_ms"], 1000*ref["full"]["velocity_kms"]["q_minus_n"],
                                   rtol=1.e-11)
        np.testing.assert_allclose(row["measured_between_pct"],
                                   100*(ref["components"]["bulk"]["response_ms"]/row["total_ms"])**2,
                                   rtol=1.e-11)
        record[name] = row
        if name == "early":
            first = resid
        else:
            record["residual_time_cosine"] = np.sum(first*resid)/np.sqrt(np.sum(first**2)*np.sum(resid**2))
    print(json.dumps(record, allow_nan=False, indent=2))


if __name__ == "__main__":
    main()
