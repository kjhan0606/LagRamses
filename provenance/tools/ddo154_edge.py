"""Append H I outside the final Iorio annulus and test distance homology."""
import csv
import json
from pathlib import Path

import numpy as np

from ddo154_hi_annuli import MAPS, HI_MASS_PER_FLUX, read_map
from ddo154_gas_structure import base, gas, stars, conversion, source, solve_disc, UNITS_TIME_S

arc = 4040*np.pi/648000
old = np.genfromtxt("original.csv", names=True, delimiter=",")
with open("reference.csv") as f:
    refs = {t["file"]: t for t in csv.DictReader(f)
            if float(t["inclination_deg"]) == 67.9 and float(t["r_inner_arcsec"]) == 390}
eps = source["gas_ring_transition_half_width_kpc"]/64
np.testing.assert_allclose(gas[-2:, 0], arc*397.5/64 + np.array([-eps, eps]), atol=1.e-14)
edges = []


def extend(fname, label):
    data, (east, north), pix, beam = read_map(Path(fname))
    pa = np.deg2rad(226.1)
    ci = np.cos(np.deg2rad(67.9))
    R = np.hypot(east*np.sin(pa)+north*np.cos(pa), (east*np.cos(pa)-north*np.sin(pa))/ci)
    fac = HI_MASS_PER_FLUX*4.04**2*pix/(1000*beam)
    np.testing.assert_allclose(data[(R>=390)&(R<420)].sum()*fac,
                               float(refs[fname]["hi_mass_signed_msun"]), rtol=1.e-10)
    profile = gas[:-1].tolist()
    active = True
    for lo in 397.5 + np.arange(10)*30:
        hi = lo+30
        values = data[(R>=lo)&(R<hi)]
        area = np.pi*(hi**2-lo**2)
        coverage = len(values)*pix/(ci*area)
        blank = np.mean(values==0)
        mass = values.sum()*fac
        sigma = mass/(area*(1000*arc)**2)
        active = active and mass>0 and .98<coverage<1.02 and blank<.5
        edges.append(dict(map=label, lo=lo, hi=hi, coverage=coverage, blank=blank,
                          negative=np.mean(values<0), mass_hi=mass, sigma_hi=sigma, used=int(active)))
        if active:
            profile += [[lo*arc/64+eps, sigma*conversion], [hi*arc/64-eps, sigma*conversion]]
    assert len(profile)>len(gas)
    profile.append([profile[-1][0]+2*eps, 0.])
    profile = np.array(profile)
    assert np.all(np.diff(profile[:, 0])>0)
    return profile


profiles = dict(cut=gas, natural=extend(MAPS[0], "natural"), robust=extend(MAPS[1], "robust"))
base.write_csv("edges.csv", edges)
curves = []
verification = []
for mesh in (512, 1024):
    for h in (.2, .65):
        for ml in (.5, .3, .7):
            orig = old[(old["mesh"]==mesh)&(old["height"]==h)&(old["ml"]==ml)]
            np.testing.assert_array_equal(orig["arcsec"], base.angles)
            for name, p in profiles.items():
                print(mesh, h, ml, name, flush=True)
                meta = dict(source, gas_exp_scaleheight_code=h/64, gas_taper_start_code=p[-1, 0],
                            gas_taper_end_code=p[-1, 0]+.5/64)
                masses, vb, vq = solve_disc(stars, p, meta, ml, mesh//2, base.r, UNITS_TIME_S, 4, dx=1/mesh)
                if name == "cut":
                    baseline = np.array(masses)
                    np.testing.assert_allclose([vb, vq], [orig["vb"], orig["vq"]], rtol=2.e-9)
                else:
                    np.testing.assert_allclose(masses[0], baseline[0])
                    expected = sum(t["mass_hi"] for t in edges if t["map"]==name and t["used"])
                    actual = (masses[1]-baseline[1])/source["gas_helium_factor"]
                    assert abs(actual/expected-1)<.03
                # Scale all lengths including heights, the mesh and box at constant surface density.
                lam = 3.7/4.04
                if mesh == 512 and ml == .5:
                    alt = meta.copy()
                    for key in ("star_exp_scaleheight_code", "gas_exp_scaleheight_code",
                                "gas_taper_start_code", "gas_taper_end_code"):
                        alt[key] *= lam
                    m2, b2, q2 = solve_disc(stars*[lam, 1], p*[lam, 1], alt, ml, mesh//2,
                                            base.r*lam, UNITS_TIME_S, 4, dx=lam/mesh)
                    np.testing.assert_allclose(m2, np.array(masses)*lam**2, rtol=2.e-10)
                    shift = np.max(abs(np.array([b2, q2])-np.sqrt(lam)*np.array([vb, vq])))
                    verification.append(shift)
                    assert shift<1.e-6
                for i, angle in enumerate(base.angles):
                    curves.append(dict(mesh=mesh, h=h, ml=ml, edge=name, angle=angle, vb=vb[i], vq=vq[i],
                                       star=masses[0], gas=masses[1], added_hi=(masses[1]-baseline[1])/1.33))
assert len(curves)==432 and len(verification)==6
base.write_csv("fields.csv", curves)
summ = dict(max_homology_error_kms=max(verification),
            edges={k: dict(end_arcsec=max(t["hi"] for t in edges if t["map"]==k and t["used"]),
                           added_HI=sum(t["mass_hi"] for t in edges if t["map"]==k and t["used"]))
                   for k in ("natural", "robust")})
Path("summary.json").write_text(json.dumps(summ, indent=2, allow_nan=False)+"\n")
print("DDO154_EDGE_VERIFIED")
