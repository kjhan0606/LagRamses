"""Check uniform QUMOND grid tests with the original parent tolerances."""
import json
from pathlib import Path
import sys
import h5py
import numpy as np
import g434_qumond_parent_target as parent
from rar_zoom_source import leaf_grid

level=int(sys.argv[1])
mode=sys.argv[2]
n=2**level
parent.N=n
report=parent.audit(Path("rank_0.log"),mode)
assert report["stars"]==report["sinks"]==0 and report["leaves"]==n**3
np.testing.assert_allclose(report["gas_mass_code"],1,rtol=3e-6,atol=0)
np.testing.assert_allclose(report["min_dt"],.0425,rtol=1e-12,atol=0)
if mode=="target":
    assert report["steps"]==621
    with h5py.File("output_00001/data_00001.h5") as h:
        attrs=h["header"].attrs
        assert np.asarray(attrs["levelmin"]).item()==level
        np.testing.assert_allclose([np.asarray(attrs[k]).item() for k in ("aexp","omega_m","omega_b","boxlen_ini")],
                                   [.020007157295234,.0493017,.0493017,100.],rtol=1e-7,atol=0)
        mass=leaf_grid(h,np.zeros(3,dtype=int),level,n)
        assert np.isfinite(mass).all() and mass.min()>0
        np.testing.assert_allclose(mass.sum(),report["gas_mass_code"],rtol=1e-10,atol=0)
        report["contrast_rms"]=float(mass.std()/mass.mean())
print(json.dumps(report,allow_nan=False,indent=2))
