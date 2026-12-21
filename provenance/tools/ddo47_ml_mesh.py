"""Nominal geometry. Compare central photometric NFW and QUMOND predictions."""
from itertools import product
from math import isclose, radians, sin
from pathlib import Path

from ddo47_fixed_halo_mesh import read, write


def summarize(delta):
    low, high = min(delta.values()), max(delta.values())
    shifts = [abs(delta[m, ml, 512] - delta[m, ml, 256])
              for m, ml in product(("NA", "R"), (0.5, 1., 2.))]
    return dict(min_kms=low, max_kms=high, max_mesh_change_kms=max(shifts))


def main():
    gaps = {}
    dark = {}
    unit = {}
    baryons = {}
    radius = {}
    for i, name in enumerate(("NA", "R")):
        for archive, path in [(True, Path(f"field_{i}.csv")),
                              (False, Path(f"fine_{i}/rings.csv"))]:
            for row in read(path):
                ml, n, angle = float(row["ml"]), int(row["cells"]), int(row["arcsec"])
                assert row["map"] == name and float(row["inc"]) == 37.4
                key = name, ml, n
                r = float(row["r"])
                assert isclose(radius.setdefault(angle, r), r, rel_tol=1.e-12)
                bar, q, halo, vq, vh = (float(row[k]) for k in ("bar","q","nfw","vq","vhalo"))
                assert min(bar, q, halo, vq, vh) > 0
                assert isclose(halo/q, (vh/vq)**2, rel_tol=1.e-12)
                # The photometric halo changes with stellar mass alone at fixed radius.
                assert isclose(dark.setdefault((angle, ml), halo-bar), halo-bar, rel_tol=1.e-11)
                if n == 512 and ml == 1:
                    if archive:
                        unit[name, angle] = bar, q, halo
                        continue
                    for old, fresh in zip(unit[name, angle], (bar, q, halo)):
                        assert isclose(old, fresh, rel_tol=1.e-8)
                assert archive == (n == 256)
                assert (angle, key) not in gaps
                baryons[angle, key] = bar
                gaps[angle, key] = (vh-vq)*sin(radians(37.4))
    cases = list(product(("NA","R"), (.5,1.,2.), (256,512)))
    angles = range(120, 211, 15)
    assert set(gaps) == set(product(angles, cases))
    rings = []
    for angle in angles:
        for m, n in product(("NA", "R"), (256,512)):
            g0, g1, g2 = (baryons[angle, (m, ml, n)] for ml in (.5,1.,2.))
            assert isclose((2*g0+g2)/3, g1, rel_tol=1.e-6)
        rings.append(dict(arcsec=angle, r_kpc=radius[angle],
                          **summarize({case:gaps[angle,case] for case in cases})))
    write("ring_envelope.csv", rings)
    # Difference the same mass, map and mesh at both radii before taking extrema.
    contrasts = []
    for a,b in [(120,210),(120,165),(165,210)]:
        contrasts.append(dict(inner_arcsec=a, outer_arcsec=b,
                              **summarize({case:gaps[b,case]-gaps[a,case] for case in cases})))
    write("radial_change.csv", contrasts)


if __name__ == "__main__":
    main()
