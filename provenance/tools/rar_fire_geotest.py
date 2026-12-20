"""Radial differences before and after changing only the directions of the baryons."""
import csv

import numpy as np


def read(name):
    with open(name+".csv") as f:
        return list(csv.DictReader(f))


def write(name, rows):
    with open(name+".csv", "x", newline="") as f:
        out = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        out.writeheader()
        out.writerows(rows)


pairs = sorted({(float(t["a"]), float(t["b"])) for t in read("intrinsic")})
assert len(pairs) == 8
variables = ("bar", "scalar", "vector", "Q")
orig = [r for r in read("forces") if float(r["cut"]) == 50.]
assert len(orig) == 160 and all(int(r["box"]) == 128 for r in orig)
curves = {("native",0):orig}
for copies in (16,40):
    src = read("g"+str(copies))
    for mode in ("ring","sphere"):
        curves[mode,copies] = [r for r in src if r["mode"] == mode]
ratios, errors = [], []
for (mode,copies), rows in curves.items():
    np.testing.assert_array_equal([float(t["radius"]) for t in rows], np.arange(1,161)/8)
    data = {float(r["radius"]): np.array([float(r[k]) for k in variables]) for r in rows}
    for a,b in pairs:
        assert min(data[a].min(),data[b].min()) > 0
        x = np.log10(data[b]/data[a])
        ratios.append(dict(mode=mode, copies=copies, a=a, b=b, **dict(zip(variables,x,strict=True)),
                           Q_minus_local=x[3]-x[2], Q_minus_scalar=x[3]-x[1]))
    for r,d in data.items():
        if 7.75 <= r <= 10.25:
            errors.append(dict(mode=mode, copies=copies, radius=r, **dict(zip(variables,d,strict=True)),
                               Q_over_scalar=d[3]/d[1], Q_over_local=d[3]/d[2]))
write("ratios",ratios)
write("profiles",errors)


def match(name, n, a, b):
    t, = [x for x in ratios if (x["mode"],x["copies"],x["a"],x["b"]) == (name,n,a,b)]
    return t


summary = []
for a,b in pairs:
    native = match("native",0,a,b)
    old, = [t for t in read("intrinsic") if (float(t["a"]),float(t["b"]),int(t["box"]),int(t["cut"])) == (a,b,128,50)]
    np.testing.assert_allclose([native[k] for k in variables], [float(old[k]) for k in variables], atol=1.e-12)
    row = dict(a=a, b=b, native_Q=native["Q"], native_excess=native["Q_minus_scalar"])
    for mode in ("ring","sphere"):
        test, ref = [match(mode,j,a,b) for j in (16,40)]
        row.update({mode+"_Q":ref["Q"],mode+"_excess":ref["Q_minus_scalar"],
                    mode+"_change_Q":abs(test["Q"]-ref["Q"]),
                    mode+"_change_excess":abs(test["Q_minus_scalar"]-ref["Q_minus_scalar"])})
    summary.append(row)
    if a >= 7.75:
        print(*row.values())
write("summary",summary)
print("FIRE_SHAPE_CHECKED")
