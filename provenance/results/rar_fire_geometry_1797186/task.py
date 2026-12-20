"""Rearrange only baryon directions, preserving mass and distance of every element."""
import csv
import sys

import numpy as np

sys.path.insert(0, ".")
from native import A0, SI, assign, check, field_at, frame, phantom, poisson, unit, write


def directions(mode, copies):
    rng = np.random.default_rng(31007 + copies)
    phase = rng.uniform(0, 2*np.pi, size=len(d))
    shift = rng.random(len(d))
    packets = []
    for j in range(copies):
        if mode == "ring":
            # Quadrature around the local ring. Keep the height and cylindrical radius.
            az = phase + (2*np.pi/copies)*j
            h, r = height, cylindrical
        else:
            # Equal mass per interval of polar cosine. Stagger azimuth by a golden angle.
            az = phase + (np.pi*(3-np.sqrt(5)))*j
            mu = (j+shift)*(2./copies) - 1.
            h, r = d*mu, d*np.sqrt(1-mu*mu)
        x = ((r*np.cos(az))[:,None]*e1 + (r*np.sin(az))[:,None]*e2 + h[:,None]*normal)
        np.testing.assert_allclose(np.linalg.norm(x, axis=1), d, rtol=1.e-12, atol=1.e-12)
        if mode == "ring":
            np.testing.assert_allclose(x@normal, height, atol=1.e-12)
        packets.append(np.column_stack([x, mass/copies]))
    np.testing.assert_allclose(sum(z[:,3].sum() for z in packets), mass.sum(), rtol=1.e-12)
    return packets


def radial(phi):
    return field_at(phi, dx, points).reshape(len(radius), len(angles), 3)


def inward(v):
    return -(v*rays).sum(axis=2).mean(axis=1)


def solve(mode):
    print(mode, copies, flush=True)
    # New spatial coordinates enter the density. The sampling frame never changes.
    mesh = assign(directions(mode, copies), n, dx)
    phi = poisson(mesh, dx, .25)
    del mesh
    g = radial(phi)
    bar = inward(g)
    scalar = bar*(.5 + np.sqrt(.25+A0/bar))
    vector = inward(g*(.5 + np.sqrt(.25+A0/np.linalg.norm(g, axis=2)))[:,:,None])
    q = inward(radial(phi + poisson(phantom(phi, dx), dx)))
    assert np.isfinite([bar, scalar, vector, q]).all()
    for j, r in enumerate(radius):
        rows.append(dict(mode=mode, copies=copies, radius=r, bar=bar[j]*SI,
                         scalar=scalar[j]*SI, vector=vector[j]*SI, Q=q[j]*SI))


check()
copies = int(sys.argv[1])
assert copies in (16, 40)
n, dx = 512, .25
with np.load("m11b_native.npz") as src, np.load("shell.npz") as shell:
    normal = frame(src["gas"], 10.)
    pieces = []
    for species in ("star", "gas"):
        z = shell[species]
        pieces.extend([src[species][:,:4], z[np.linalg.norm(z[:,:3], axis=1) <= 50.]])
    baryons = np.concatenate(pieces)
with open("masses.csv") as f:
    mass50 = sum(float(r["mass"]) for r in csv.DictReader(f)
                 if r["species"] in ("star","gas") and float(r["radius"]) == 50)
mass = baryons[:,3]
np.testing.assert_allclose(mass.sum(), mass50, rtol=1.e-12)
xyz = baryons[:,:3]
d, height = np.linalg.norm(xyz, axis=1), xyz@normal
cylindrical = np.linalg.norm(xyz-height[:,None]*normal, axis=1)
e1 = unit(np.cross(normal, np.eye(3)[np.argmin(abs(normal))]))
e2 = np.cross(normal, e1)
radius = np.arange(1, 161)/8
angles = np.arange(256)*(2*np.pi/256)
rays = np.cos(angles[:,None])*e1 + np.sin(angles[:,None])*e2
points = (radius[:,None,None]*rays).reshape(-1, 3)
rows = []
for model in ("ring", "sphere"):
    solve(model)
write("geometry", rows)
print("FIRE_GEOMETRY_VERIFIED")
