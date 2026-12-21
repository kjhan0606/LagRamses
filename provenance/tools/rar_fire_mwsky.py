"""Test the two-annulus acceleration contrast with gas and paired circular injections."""
from pathlib import Path
import json
import sys

import h5py
import numpy as np
from scipy.ndimage import gaussian_filter

sys.path.insert(0, ".")
from native import SI, unit, frame, write
from remote import BASE, Remote


class Snapshot(Remote):
    block = 16*1024**2


def gas_data(host, audit):
    pin = json.loads(Path("pin.json").read_text())
    assert pin["run"] == host + "_res7100" and audit["host"] == host
    head = pin["header"]
    h, a = head["HubbleParam"], head["Time"]
    box = head["BoxSize"]/h
    blocks = []
    with open("ranges.tsv", "x") as log:
        for i, part in enumerate(pin["parts"]):
            url = BASE + pin["run"] + f"/output/snapdir_600/snapshot_600.{i}.hdf5"
            assert part["url"] == url
            with Snapshot(url, log, 5*1024**3) as src, h5py.File(src, "r") as f:
                assert (src.size, src.etag) == (part["size"], part["etag"])
                for key, val in head.items():
                    np.testing.assert_array_equal(f["Header"].attrs[key], val)
                np.testing.assert_array_equal(f["Header"].attrs["NumPart_ThisFile"], part["counts"])
                g = f["PartType0"]
                assert len(g["Coordinates"]) == part["counts"][0]
                for start in range(0, part["counts"][0], 524288):
                    sl = slice(start, start+524288)
                    x = g["Coordinates"][sl].astype(float)/h - pin["center"]
                    x = a*(x - box*np.rint(x/box))
                    take = np.linalg.norm(x, axis=1) <= 20
                    if take.any():
                        m = g["Masses"][sl].astype(float)[take]*(1.e10/h)
                        v = g["Velocities"][sl][take].astype(float)*np.sqrt(a) - pin["velocity"]
                        neutral = g["NeutralHydrogenAbundance"][sl][take].astype(float)
                        blocks.append(np.column_stack((x[take], m, v, neutral)))
            print(host, "part", i, flush=True)
    gas = np.vstack(blocks)
    assert np.isfinite(gas).all() and len(gas) == audit["inside"][0][0]
    assert gas[:, 3].min() > 0 and 0 <= gas[:, 7].min() <= gas[:, 7].max() <= 1.00001
    np.testing.assert_allclose(gas[:, 3].sum(), audit["mass"][0][0], rtol=1.e-10)
    np.testing.assert_allclose(frame(gas, 10.), audit["gas_axis"], atol=1.e-10)
    return gas


n, dx = 480, .1
x = ((np.arange(n)-(n-1)/2)*dx)[:, None]
y = x.T
aperture = (x*x+y*y <= 15**2)


def infer(light, sigma):
    w = light*aperture
    w /= w.sum()
    ab = np.sum(w*x*y)
    cov = np.array([[(w*x*x).sum(), ab], [ab, (w*y*y).sum()]]) - np.eye(2)*sigma**2
    eig, axes = np.linalg.eigh(cov)
    if eig[0] <= 0:
        return None
    inc = np.rad2deg(np.arccos(np.sqrt(eig[0]/eig[1])))
    pa = (np.rad2deg(np.arctan2(*axes[::-1, 1]))+90)%180-90
    return (inc, pa) if 20 <= inc <= 80 else None


def basis(inc, pa):
    i, p = np.deg2rad([inc, pa])
    u = np.cos(p)*x + np.sin(p)*y
    v = (-np.sin(p)*x + np.cos(p)*y)/np.cos(i)
    r = np.hypot(u, v)
    return r, np.sin(i)*u/np.maximum(r, 1.e-12)


def recover(light, moments, radius, factor):
    use = (radius >= 7) & (radius < 14)
    idx = np.floor(2*(radius[use]-7)).astype(int)
    def add(a):
        return np.bincount(idx, weights=a, minlength=14)
    f = factor[use]
    w = light[use]
    total = add(w)
    den = add(w*f*f)
    side = add(w*(f > 0))
    if total.min() < .01*total.sum() or den.min() <= 0:
        return None, "flux"
    if ((side < .2*total) | (side > .8*total)).any():
        return None, "sides"
    speed = np.stack([add(m[use]*f)/den for m in moments])
    assert np.isfinite(speed).all()
    if speed.min() <= 0:
        return None, "velocity"
    return speed, "ok"


def contrast(a, b):
    diff = 2*np.log10(a/b)
    return diff[6:].mean() - diff[:6].mean()


def check():
    r, f = basis(60, 17)
    light = np.exp(-.5*(r/2)**2)
    sigma = .4
    np.testing.assert_allclose(infer(gaussian_filter(light, sigma/dx), sigma), [60, 17], atol=.01)
    speed, status = recover(np.ones_like(r), [f*170], r, f)
    assert status == "ok"
    np.testing.assert_allclose(speed, 170.)
    assert abs(contrast(speed[0], 1.35*speed[0])) < 1.e-12
    assert recover((f > 0).astype(float), [f], r, f)[1] == "sides"


def run():
    check()
    host = Path("host.txt").read_text().strip()
    audit = json.loads(Path("audit.json").read_text())
    ref = np.genfromtxt("original.csv", delimiter=",", names=True, dtype=None, encoding="utf8")
    t = ref[ref["n"] == 512]
    assert (t["host"] == host).all()
    np.testing.assert_array_equal(t["r"], np.arange(.75, 18, .5))
    radii = np.r_[0., t["r"]]
    curves = [np.r_[0., np.sqrt(t["r"]*t[key]/SI)] for key in ("native", "Q")]
    assert np.isfinite(curves).all()
    gas = gas_data(host, audit)
    axis = np.array(audit["gas_axis"])
    e = unit(np.cross(axis, np.eye(3)[np.argmin(abs(axis))]))
    xyz, w = gas[:, :3], gas[:, 3]*gas[:, 7]
    z = xyz@axis
    cyl = np.linalg.norm(xyz-z[:, None]*axis, axis=1)
    tangential = np.array([np.interp(cyl, radii, v) for v in curves])
    rows, rings = [], []
    for az in range(0, 360, 45):
        a = np.deg2rad(az)
        X = np.cos(a)*e + np.sin(a)*np.cross(axis, e)
        Y = np.cross(axis, X)
        u = xyz@X
        for inc in (45, 60, 75):
            c, s = np.cos(np.deg2rad(inc)), np.sin(np.deg2rad(inc))
            v = xyz@(c*Y-s*axis)
            los = gas[:, 4:7]@(s*Y+c*axis)
            pos = np.floor(np.column_stack((u, v))/dx+n/2).astype(int)
            assert pos.min() >= 0 and pos.max() < n
            flat = pos[:, 0]*n+pos[:, 1]
            def image(q):
                return np.bincount(flat, weights=w*q, minlength=n*n).reshape(n, n)
            flux = image(1.)
            injections = tangential*(s*u/np.maximum(cyl, 1.e-12))
            source = np.stack((flux, image(los), image(injections[0]), image(injections[1])))
            np.testing.assert_allclose(flux.sum(), w.sum(), rtol=1.e-10)
            for beam in (.5, 1., 2.):
                sigma = beam/np.sqrt(8*np.log(2))
                def blur(arr):
                    return gaussian_filter(arr, (0, sigma/dx, sigma/dx), mode="constant")
                light, *data = blur(source)
                np.testing.assert_allclose(light.sum(), flux.sum(), rtol=1.e-10)
                for method, fit in (("true", (inc, 0.)), ("light", infer(light, sigma))):
                    tag = dict(host=host, az=az, inc=inc, beam=beam, geometry=method)
                    status = "geometry"
                    speed = None
                    if fit is not None:
                        radius, f = basis(*fit)
                        thin = blur(np.stack([flux*f*np.interp(radius, radii, vel) for vel in curves]))
                        speed, status = recover(light, [*data, *thin], radius, f)
                    for k, target in enumerate(("gas", "native", "Q")):
                        dn = dq = sep = ""
                        outcome = "failed"
                        if speed is not None:
                            dn, dq = [contrast(speed[k], p) for p in speed[-2:]]
                            sep = contrast(speed[-2], speed[-1])
                            assert abs(dq - dn - sep) < 1.e-12
                            outcome = "tie" if abs(abs(dn)-abs(dq)) < 1.e-4 else ("native" if abs(dn)<abs(dq) else "Q")
                        rows.append(dict(**tag, target=target, status=status, fit_i=fit[0] if fit else "",
                                         fit_pa=fit[1] if fit else "", native=dn, Q=dq, separation=sep, closer=outcome))
                    if speed is not None:
                        for j, vel in enumerate(speed.T):
                            rings.append(dict(**tag, r=7.25+.5*j, gas=vel[0], injected_N=vel[1],
                                              injected_Q=vel[2], thin_N=vel[3], thin_Q=vel[4]))
        print(host, "azimuth", az, flush=True)
    assert len(rows) == 432 and len(rings) == 14*sum(t["status"]=="ok" and t["target"]=="gas" for t in rows)
    write("sky", rows)
    if rings:
        write("recovered", rings)
    print("MW_SKY_VERIFIED")


if __name__ == "__main__":
    run()
