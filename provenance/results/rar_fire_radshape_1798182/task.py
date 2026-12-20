"""Separate normalization, radial trend and departures from that trend in six rings."""
import csv
import numpy as np

HOSTS = ("m11b", "m11d", "m11e", "m11i", "m11q", "m11h")
R = np.arange(7.25, 10., .5)
X = R - R.mean()
rows, grid, maps = [], [], []


def read(name):
    with open(name + ".csv") as f:
        return list(csv.DictReader(f))


def write(name, data):
    with open(name + ".csv", "x", newline="") as f:
        writer = csv.DictWriter(f, list(data[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(data)


def col(data, name):
    return np.array([float(row[name]) for row in data])


def rms(y):
    return np.sqrt(np.mean(y*y))


def profiles(y):
    assert y.shape == (6,) and np.isfinite(y).all()
    # Unit vector also handles a non-positive mean and never takes a logarithm.
    z = y / rms(y)
    cen = z - z.mean()
    local = cen - X*(X@cen)/(X@X)
    np.testing.assert_allclose([local.sum(), local@X], [0., 0.], atol=1.e-13)
    return dict(full=y, shape=z, local=local)


def score(info, y, total, q):
    out = {}
    for k, u in profiles(y).items():
        l, v = profiles(total)[k], profiles(q)[k]
        gap, e, eq = rms(v-l), rms(u-l), rms(u-v)
        assert gap > 1.e-12
        axis = ((u-l)@(v-l))/((v-l)@(v-l))
        np.testing.assert_allclose(e**2-eq**2, (2*axis-1)*gap**2, rtol=1.e-9, atol=1.e-12)
        row = dict(**info, mode=k, n_nonpositive=int(sum(y<=0)), gap=gap,
                   err_total=e, err_Q=eq, err_gap=e/gap, along=axis,
                   nearer_total=int(e<eq), below_gap=int(e<gap))
        out[k] = row
        rows.append(row)
    return out


def subset(data, **kw):
    return [t for t in data if all(t[key] == str(val) for key, val in kw.items())]


# Independent checks of amplitude invariance and the linear projection.
test = 2 + X*X + .3*X
for k in ("shape", "local"):
    np.testing.assert_allclose(profiles(9*test)[k], profiles(test)[k], atol=1.e-13)
np.testing.assert_allclose(profiles(3+X)["local"], 0., atol=1.e-13)
np.testing.assert_allclose(profiles(test)["local"], (X**2-np.mean(X**2))/rms(test))
assert rms(profiles(3+X)["shape"] - profiles(3-X)["shape"]) > 0.

for host in HOSTS:
    pilot = int(host=="m11h")
    acc, views = read(host+"_accel"), read(host+"_profiles")
    assert len(acc)==324 and len(views)==96 and all(t["host"]==host for t in acc+views)
    for tracer in ("all", "neutral_proxy"):
        fields = {}
        for n in (512, 384, 256):
            a = sorted(subset(acc, n=n, tracer=tracer, width=1.5, height=6.0), key=lambda t:float(t["r"]))
            np.testing.assert_array_equal(col(a, "r"), R)
            l, q = col(a,"total"), col(a,"Q")
            fields[n] = (l, q)
            for method in ("rotation", "pressure", "steady", "short", "wide", "quad"):
                y = col(a,method)
                rec = score(dict(host=host, pilot=pilot, tracer=tracer, n=n, beam=0, angle=-1,
                                 regular=-1, method=method), y, l, q)
                if tracer=="all" and n==512:
                    prev, = subset(read("primary"), host=host, method=method)
                    for key in ("gap", "err_total", "err_Q", "along"):
                        np.testing.assert_allclose(rec["full"][key], float(prev[key]))
        for k in ("full", "shape", "local"):
            l, q = [profiles(v)[k] for v in fields[512]]
            sep = rms(l-q)
            def change(n):
                a, b = [profiles(v)[k] for v in fields[n]]
                return max(rms(a-l), rms(b-q), rms((a-b)-(l-q))) / sep
            grid.append(dict(host=host,pilot=pilot,tracer=tracer,mode=k,
                             rel384=change(384),rel256=change(256)))
    for beam in (1, 2):
        for angle in range(0,360,45):
            a = sorted(subset(views, beam=beam, angle=angle, width=1.5), key=lambda t:float(t["r"]))
            np.testing.assert_array_equal(col(a, "r"), R)
            regular = int(all(int(t["valid"]) and int(t["regular"]) for t in a))
            l, q = col(a,"total"), col(a,"Q")
            rot = col(a,"rotation")
            for method, y in (("rotation",rot), ("thermal",rot+col(a,"kin")+col(a,"thermal_term"))):
                score(dict(host=host,pilot=pilot,tracer="map",n=512,beam=beam,angle=angle,
                           regular=regular,method=method), y, l, q)

for host in HOSTS:
    for beam in (1,2):
        for method in ("rotation", "thermal"):
            for k in ("full", "shape", "local"):
                a = [r for r in rows if r["host"]==host and r["beam"]==beam and
                     r["mode"]==k and r["method"]==method]
                assert len(a)==8
                maps.append(dict(host=host, beam=beam, method=method, mode=k,
                                 regular=sum(t["regular"] for t in a),
                                 nearer_total=sum(t["nearer_total"] for t in a),
                                 below_gap=sum(t["below_gap"] for t in a),
                                 median_ratio=np.median(col(a,"err_gap"))))
                if k=="full":
                    old, = subset(read("selected"),host=host,beam=beam,method=method,cut="all")
                    assert int(old["nearer_total"])==maps[-1]["nearer_total"]
                    np.testing.assert_allclose(float(old["err_gap"]),maps[-1]["median_ratio"])
assert len(rows)==6*(2*3*6+2*8*2)*3 and len(grid)==36 and len(maps)==72
write("scores",rows)
write("grid",grid)
write("maps",maps)
print("FIRE_RADSHAPE_VERIFIED")
