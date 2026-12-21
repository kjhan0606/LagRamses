"""Forecast with published ring errors and frozen model curves. Never parse observed speeds."""
from itertools import product
from math import hypot, isclose, log, log10, radians, sin
from zipfile import ZipFile
from pathlib import Path
from ddo47_fixed_halo_mesh import read, write

ANGLES = (120, 165, 210)
WEIGHTS = (-0.5, 1., -0.5)


def published_errors():
    expected = ['#', 'R["]', 'R[kpc]', 'Vr[km/s]', 'err_Vr', 'Va[km/s]', 'err_Va',
                'Vc[km/s]', 'err_Vc', 'Vd[km/s]', 'err_Vd', 'Sdens', 'err_Sdens']
    with ZipFile(Path("archive_path.txt").read_text().strip()) as archive:
        lines = archive.read("finalrot/ddo47_onlinetab.txt").decode("ascii").splitlines()
    assert any(line.split() == expected for line in lines)
    assert any(line.startswith("# Distance: 5.2 Mpc") for line in lines)
    assert any(line.startswith("# Mean Inclination: 37.4 degree") for line in lines)
    errors = {}
    for line in lines:
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        words = line.split()
        assert len(words) == len(expected)-1
        r = float(words[0])
        if r in range(120, 211, 15):
            assert r not in errors
            errors[r] = float(words[7])
    assert set(errors) == set(range(120, 211, 15)) and min(errors.values()) > 0
    return errors


def main():
    errors = published_errors()
    projection = sin(radians(37.4))
    write("ring_errors.csv", [dict(arcsec=r, sigma_circular_kms=s,
                                   sigma_projected_kms=s*projection) for r,s in sorted(errors.items())])
    profiles = {}
    for i, m in enumerate(("NA","R")):
        for n, filename in [(256,f"field_{i}.csv"), (512,f"fine_{i}.csv")]:
            for row in read(filename):
                r = int(row["arcsec"])
                if int(row["cells"]) != n or r not in ANGLES:
                    continue
                assert row["map"] == m and float(row["inc"]) == 37.4
                key = (m,n,float(row["ml"]))
                profile = profiles.setdefault(key,{})
                assert r not in profile
                profile[r] = (float(row["vq"]), float(row["vhalo"]))
    assert set(profiles) == set(product(("NA","R"), (256,512), (0.5,1.,2.)))
    rows = []
    s0,s1,s2 = (errors[r] for r in ANGLES)
    for (m,n,ml), profile in sorted(profiles.items()):
        q,h = zip(*(profile[r] for r in ANGLES))
        # Difference in the predicted rise between the two fixed endpoints.
        delta = (q[2]-q[0])-(h[2]-h[0])
        # In log acceleration the radius factors cancel in the model difference.
        gap = sum(w*2*log10(v/u) for w,v,u in zip(WEIGHTS,q,h))
        row = dict(map=m,cells=n,ml=ml,endpoint_gap_los_kms=projection*delta,
                   endpoint_sigma_indep_los_kms=projection*hypot(s0,s2),
                   endpoint_sigma_max_los_kms=projection*(s0+s2),
                   endpoint_separation_indep=abs(delta)/hypot(s0,s2),
                   triplet_gap_dex=gap)
        for model,speeds in [('q',q),('halo',h)]:
            terms = [2*w*s/(log(10)*v) for w,s,v in zip(WEIGHTS,(s0,s1,s2),speeds)]
            sigma = sum(t*t for t in terms)**0.5
            row[f'triplet_sigma_indep_{model}_dex'] = sigma
            row[f'triplet_sigma_max_{model}_dex'] = sum(map(abs,terms))
            row[f'triplet_separation_indep_{model}'] = abs(gap)/sigma
        rows.append(row)
    ref = read("radial_change.csv")[0]
    assert (ref["inner_arcsec"],ref["outer_arcsec"]) == ("120","210")
    rise = [r['endpoint_gap_los_kms'] for r in rows]
    assert isclose(min(rise),-float(ref["max_kms"]),abs_tol=1e-10)
    assert isclose(max(rise),-float(ref["min_kms"]),abs_tol=1e-10)
    write("forecasts.csv", rows)
    write("ranges.csv", [dict(quantity=k,minimum=min(r[k] for r in rows),
                              maximum=max(r[k] for r in rows)) for k in rows[0]
                         if k not in ('map','cells','ml')])


if __name__ == "__main__":
    main()
