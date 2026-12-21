"""Find the distance or inclination offset that imitates a rotation amplitude."""
import csv
import numpy as np


def write(name, rows):
    with open(name + ".csv", "x", newline="") as stream:
        table = csv.DictWriter(stream, rows[0].keys(), lineterminator="\n")
        table.writeheader()
        table.writerows(rows)


def rms(x):
    return np.sqrt(np.mean(x*x))


def panels(r):
    return {"inner": (r >= 3.25) & (r <= 6.75),
            "fit": (r >= 7.25) & (r <= 9.75),
            "outer": (r >= 10.25) & (r <= 13.75)}


def inclination(dex, i):
    arg = np.sin(np.deg2rad(i)) * 10**(dex/2)
    if arg > 1:
        return ""
    fit = np.rad2deg(np.arcsin(arg))
    check = (np.sin(np.deg2rad(fit))/np.sin(np.deg2rad(i)))**2
    np.testing.assert_allclose(check, 10**dex, rtol=1.e-12)
    return fit - i


def project():
    estimates, tests = [], []
    for j, host in enumerate(("m12i", "m12f", "m12m")):
        t = np.genfromtxt(f"ref{j}.csv", delimiter=",", names=True, dtype=None, encoding="utf8")
        assert (t["host"] == host).all()
        for n, cut in [(512, 20), (256, 20), (384, 20), (384, 30)]:
            g = t[(t["n"] == n) & (t["cut"] == cut)]
            r = g["r"]
            np.testing.assert_array_equal(r, np.arange(.75, 18., .5))
            use = panels(r)
            assert [int(mask.sum()) for mask in use.values()] == [8, 6, 8]
            for target, col in (("gravity", "native"), ("motion", "rot")):
                info = dict(host=host, n=n, cut=cut, target=target)
                fit = use["fit"]
                d = np.log10(g[col][fit] / g["Q"][fit]).mean()
                factor = 10**d
                estimates.append(dict(**info, dex=d, D_percent=100*(factor-1),
                                      max_true_i=np.rad2deg(np.arcsin(min(1., 1/np.sqrt(factor)))),
                                      **{f"di_{i}": inclination(d, i) for i in (30, 45, 60, 75)}))
                for region, sel in use.items():
                    assert min(g[col][sel]) > 0 and min(g["Q"][sel]) > 0
                    diff = np.log10(g[col][sel]/g["Q"][sel])
                    gas = np.log10(g["rot"][sel]/g["native"][sel])
                    resid = diff - d
                    np.testing.assert_allclose(resid, np.log10(g[col][sel]/factor/g["Q"][sel]), atol=5.e-15)
                    if region == "fit":
                        assert abs(resid.mean()) < 1.e-14
                    tests.append(dict(**info, region=region, before=rms(diff), after=rms(resid),
                                      mean_after=resid.mean(), gas_rms=rms(gas),
                                      gas_neff_min=min(g["neff"][sel])))
    assert len(estimates) == 24 and len(tests) == 72
    write("projection", estimates)
    write("spatial", tests)
    print("MW_PROJECTION_VERIFIED")


if __name__ == "__main__":
    project()
