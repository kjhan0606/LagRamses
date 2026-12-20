"""Compare a float32 round trip with the z=99 GRAFIC files on identical modes."""
import csv
import json

import numpy as np
from scipy.fft import rfftn, irfftn
import peak_signed_budget as p


def moments(pair):
    def power(x):
        return p.binned(np.where(p.use, x, 0.))

    q, l = pair
    result = {}
    for tag, a, b in zip(("signed", "rounded", "file"), q, l):
        result[tag] = np.array([power(abs(a)**2), power(abs(b)**2),
                                power((a*b.conj()).real)])
    for label, (a, b, c) in zip("ql", pair):
        result[label] = np.array([power(abs(a-b)**2), power(abs(a-c)**2),
                                  power(abs(b-c)**2)])
    return result


def rows(field, stats):
    def corr(m):
        return m[2]/np.sqrt(m[0]*m[1])
    for lo, hi in [(1,222), (1,4), (4,8), (8,16), (16,32), (32,64), (64,128), (128,222)]:
        selection = (p.shell >= lo**2) & (p.shell < hi**2)
        band = {k: v[:,selection].sum(axis=1) for k,v in stats.items()}
        row = dict(field=field, lower=lo, upper=hi)
        for tag in ("signed", "rounded", "file"):
            row[tag+"_r"] = corr(band[tag])
        for i, label in enumerate("ql"):
            ref = band["signed"][i]
            row[label+"_variance_fraction"] = ref/stats["signed"][i].sum()
            for tag, err in zip(("rounding", "file", "difference"), band[label]):
                row[label+"_"+tag+"_relative_rms"] = np.sqrt(err/ref)
            for tag in ("rounded", "file"):
                row[label+"_"+tag+"_power_ratio"] = band[tag][i]/ref
        assert all(np.isfinite(x) for x in list(row.values())[1:])
        yield row


def simulate(noise, column, names, scales):
    k = p.k
    base = np.sqrt(p.meta["force_pnorm"]*p.dk**3*k**p.meta["nspec"])
    coeff = [np.r_[0.,base*p.spline(t,column,k)*scale/(k**2 if column==11 else 1.)]
             for t, scale in zip(p.tf, scales)]
    stats = {}
    if column == 11:
        divergence = np.zeros((2,3,*noise.shape), dtype=np.complex128)
    for component, label in enumerate(names):
        pair = []
        for i, data in enumerate(p.inputs(label)):
            measured = rfftn(data, norm="forward")
            forecast = noise*coeff[i][p.s]
            if column == 11:
                forecast *= 1j*p.dk*p.axes[component]
            # Condition on the actual excluded modes before rounding in real space.
            forecast[~p.use] = measured[~p.use]
            field = irfftn(forecast, norm="forward")
            rounded = rfftn(field.astype("<f4").astype(float), norm="forward")
            del field
            pair.append((forecast, rounded, measured))
            if column == 11:
                for j, modes in enumerate(pair[-1]):
                    divergence[i,j] += (1j*p.dk*p.axes[component])*modes
        for key, value in moments(pair).items():
            stats[key] = stats.get(key, 0.) + value
        del pair
    yield from rows("velocity" if column == 11 else "density", stats)
    if column == 11:
        yield from rows("divergence", moments(divergence))


if __name__ == "__main__":
    noise = p.seed()
    result = list(simulate(noise, 2, ["ic_deltab"], [1.,1.]))
    result.extend(simulate(noise, 11, ["ic_velb"+x for x in "xyz"],
                  [p.meta["velocity_factor_km_s_per_Mpc_h"],p.meta["lcdm_velocity_factor"]]))
    with open("previous.csv") as f:
        prior = list(csv.DictReader(f))
    for row, old in zip([r for r in result if r["field"]!="divergence" and r["upper"]-r["lower"]!=221],
                        prior, strict=True):
        assert all(str(row[k])==old[k] for k in ("field","lower","upper"))
        np.testing.assert_allclose([row["signed_r"], row["file_r"]],
                                   [float(old["predicted_r"]),float(old["measured_r"])],
                                   rtol=0., atol=1.e-10)
    with open("precision.csv","w") as f:
        writer = csv.DictWriter(f,fieldnames=list(result[0]),lineterminator="\n")
        writer.writeheader()
        writer.writerows(result)
    print(json.dumps([r for r in result if r["upper"]==222],indent=2,allow_nan=False))
