"""Quantify actual primordial commits on a fresh one-rank QUMOND mesh."""
import hashlib
import json
import math
from pathlib import Path
import re
import sys

import h5py
import numpy as np

log = Path("fresh/rank_0.log").read_text()
steps = int(sys.argv[1]) if len(sys.argv)>1 else 160


def rows(tag, n):
    # Intel list-directed output can omit E for a three-digit exponent.
    def number(x):
        return float(re.sub(r"^([-+0-9.]+)([-+]\d{3})$", r"\1E\2", x.replace("D","E")))
    vals = [[number(x) for x in s.split(None,n)[:n]] for s in log.split("RAR_"+tag+"_V1")[1:]]
    assert all(len(r)==n and all(map(math.isfinite,r)) for r in vals)
    return vals


def inventory(name):
    chunks = re.split(r"RAR_GLOBAL_INVENTORY_V1\s*"+name+r"\s+",log)[1:]
    values = np.array([list(map(float,s.split(None,34)[:34])) for s in chunks])
    assert values.shape==(steps,34) and np.isfinite(values).all()
    np.testing.assert_array_equal(values[:,0],np.arange(steps))
    return values


before = inventory("before_native_return")
after = inventory("after_native_birth")
births = rows("STELLAR_BIRTH",13)
sources = rows("POPIII",12)
commits = rows("STELLAR_COMMIT",29)
assert births and all(b[1]==7 for b in births)
assert not after[:,33].any() and not after[:,29].any()
assert before[0,8]==0 and after[-1,25]==len(births)
drift = np.max(abs(after[:,3]+after[:,26]-before[0,3]))
assert drift<2.e-11
fields = rows("QUMOND_PUBLICATION",10)
residual = max(abs(x) for r in fields for x in r[5:7])
assert fields[-1][0]==steps-1 and residual<=1.e-9
assert all(0<=s[5]<=s[6] and min(s[7:])>=0 for s in sources)
positive = [s for s in sources if s[8]>0]
with h5py.File("fresh/output_00001/data_00001.h5") as f:
    h=f["header"].attrs
    assert h["qumond_particle_cloud_width"].item()==h["qumond_sink_cloud_width"].item()==1/32
    assert h["nstep_coarse"].item()==steps and h["qumond_source_mode"].item()==127
    assert h["rar_early_gas_level"].item()==7
    p=f["particles"]
    assert hashlib.sha256(p["stellar_source_model_values"][:].astype("<f8").tobytes()).hexdigest()==(
        "a69c395b338ae24fa852f9646a75d4bf3dbb42ecca6e0c997e7d15ba0c36c4a4")
    valid=p["identity"][:]>0
    z=p["metallicity"][:][valid]
    assert np.isfinite(z).all() and np.all(z>=0) and len(z)==len(births)
    initial=p["mp0"][:][valid].sum()
    current=p["mass"][:][valid].sum()
    np.testing.assert_allclose(current,after[-1,26],rtol=1.e-11)
    np.testing.assert_allclose(initial,sum(b[6] for b in births),rtol=1.e-11)
    result=dict(a=h["aexp"].item(),stars=len(z),zero_metal=int((z==0).sum()),max_birth_Z=z.max(),
                p3_intervals=len(sources),stellar_commits=len(commits),positive_p3_returns=len(positive),
                p3_mass_msun=sum(s[8] for s in sources),p3_energy_erg=sum(s[9] for s in sources),
                max_age_gyr=max((s[6] for s in sources),default=None),initial_star_mass=initial,
                final_star_mass=current,final_gas_metal_mass=after[-1,8],mass_drift=drift,
                residual=residual,bytes=Path(f.filename).stat().st_size)

# Check local transactions before subsequent cooling and transport.
by_key = {tuple(c[:5]): c for c in commits}
assert len(by_key)==len(commits)
elements = rows("STELLAR_ELEMENT",9)
seen = set()
for e in elements:
    key, element = tuple(e[:5]), int(e[5])
    assert key in by_key and 1<=element<=11 and e[6]==6+element
    assert (key,element) not in seen
    seen.add((key,element))
    assert min(e[7:])>=0 and math.isclose(e[7],e[8],rel_tol=1e-8)
assert len(seen)==11*len(commits)
for c in commits:
    assert min(c[6],c[10],c[15])>=0 and c[15]<=c[10]*(1+1e-8)
    assert math.isclose(c[6],c[10],rel_tol=1e-8,abs_tol=1e-18)
assert len({tuple(s[:5]) for s in sources})==len(sources)
thermal = []
for s in sources:
    c = by_key[tuple(s[:5])]
    assert math.isclose(s[8]/c[7],c[10],rel_tol=1e-8,abs_tol=1e-18)
    assert (s[8]>0)==(s[9]>0)
    if s[8]>0:
        assert c[10]>0
        heat = (c[14]-math.fsum(v*v for v in c[11:14])/(2*c[10]))*c[9]
        assert math.isclose(heat,s[9],rel_tol=1e-7)
        thermal.append(heat)
    else:
        assert c[10:15]==[0.]*5
returned = math.fsum(c[6] for c in commits)
assert math.isclose(initial-current,returned,rel_tol=1e-8,abs_tol=1e-17)
onset = 2.521 * (3.012/2.521)**(math.log(100/120)/math.log(80/120))
assert all(s[6]*1000>onset for s in positive)
result.update(element_receipts=len(seen),all_mass_return_code=returned,
              predicted_onset_myr=onset,measured_heat_erg=math.fsum(thermal),
              first_positive_start_myr=min((s[5]*1000 for s in positive),default=None),
              first_positive_end_myr=min((s[6]*1000 for s in positive),default=None),
              positive_particles=len({s[2] for s in positive}))
print(json.dumps(result,indent=2,allow_nan=False))
if steps>=200:
    assert positive and min(s[5]*1000 for s in positive)<=onset and after[-1,8]>0
