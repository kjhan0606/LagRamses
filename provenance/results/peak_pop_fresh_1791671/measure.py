"""Quantify actual primordial commits on a fresh one-rank QUMOND mesh."""
import hashlib
import json
import math
from pathlib import Path
import re

import h5py
import numpy as np

log = Path("fresh/rank_0.log").read_text()


def rows(tag, n):
    vals = [list(map(float,s.split(None,n)[:n])) for s in log.split("RAR_"+tag+"_V1")[1:]]
    assert all(len(r)==n and all(map(math.isfinite,r)) for r in vals)
    return vals


def inventory(name):
    chunks = re.split(r"RAR_GLOBAL_INVENTORY_V1\s*"+name+r"\s+",log)[1:]
    values = np.array([list(map(float,s.split(None,34)[:34])) for s in chunks])
    assert values.shape==(160,34) and np.isfinite(values).all()
    np.testing.assert_array_equal(values[:,0],np.arange(160))
    return values


before = inventory("before_native_return")
after = inventory("after_native_birth")
births = rows("STELLAR_BIRTH",13)
sources = rows("POPIII",12)
commits = rows("STELLAR_COMMIT",10)
assert births and all(b[1]==7 for b in births)
assert not after[:,33].any() and not after[:,29].any()
assert before[0,8]==0 and after[-1,25]==len(births)
drift = np.max(abs(after[:,3]+after[:,26]-before[0,3]))
assert drift<2.e-11
fields = rows("QUMOND_PUBLICATION",10)
residual = max(abs(x) for r in fields for x in r[5:7])
assert fields[-1][0]==159 and residual<=1.e-9
assert all(0<=s[5]<=s[6] and min(s[7:])>=0 for s in sources)
positive = [s for s in sources if s[8]>0]
with h5py.File("fresh/output_00001/data_00001.h5") as f:
    h=f["header"].attrs
    assert h["qumond_particle_cloud_width"].item()==h["qumond_sink_cloud_width"].item()==1/32
    assert h["nstep_coarse"].item()==160 and h["qumond_source_mode"].item()==127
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
print(json.dumps(result,indent=2,allow_nan=False))
