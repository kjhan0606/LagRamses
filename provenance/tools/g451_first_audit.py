"""Check the first G451 hydro step and the model-specific gravity records."""
import json
from pathlib import Path
import re
import sys

import numpy as np
from check_qumond_cosmo_step import records


def audit(model, control=None):
    root = Path(".") if control is None else control
    level = 20 if control is None else 22
    log = (root/"rank_0.log").read_text()
    assert "Run completed" in log and "FFTW3 CPU direct Poisson solver enabled" in log
    assert log.count("IC/namelist omega_b consistent:")>=5
    slot = 19 if model=="q" else 18
    assert re.search(rf"RAR_BIRTH_MASK slot={slot} min_level=\s*{level}\s+cut=\s*0\.500",log)
    assert re.search(r"Main step=\s*1\b",log)
    prefix = "before_native_return" if model=="q" else "before_agn"
    size = 34 if model=="q" else 33
    normalized = re.sub(r"RAR_GLOBAL_INVENTORY_V1\s*", "RAR_GLOBAL_INVENTORY_V1",log)
    begin = records(normalized,"RAR_GLOBAL_INVENTORY_V1"+prefix,size)
    assert len(begin) and np.isfinite(begin).all() and begin[0,0]==0
    assert np.all(begin[:,2]==slot) and np.all(begin[:,3]>0) and np.all(begin[:,7]>0)
    np.testing.assert_allclose(begin[:,9]/begin[:,3],.76,atol=1e-6,rtol=0)
    np.testing.assert_allclose(begin[:,10]/begin[:,3],.24,atol=1e-6,rtol=0)
    assert np.all(begin[:,8]==0) and np.all(begin[:,slot+2]>0)
    result=dict(model=model,initial_gas_mass_box=float(begin[0,3]),
                inventory_epoch=float(begin[0,1]),inventory_leaves=int(begin[0,slot+3]),
                hydrogen_fraction=float(begin[0,9]/begin[0,3]),helium_fraction=float(begin[0,10]/begin[0,3]))
    if model=="l":
        expected=json.loads(Path("capacity.json").read_text())["initial_lcdm_hierarchy"]["cdm"]
        if control is not None:
            expected=json.loads((control/"summary.json").read_text())["total_cdm"]
        assert int(begin[0,22])==expected
        assert "FFT direct solve DONE" in log
        np.testing.assert_allclose(begin[0,23],1-.0493017/.315,rtol=1e-7)
        result.update(initial_cdm=expected,cdm_mass_box=float(begin[0,23]))
    else:
        pub=records(log,"RAR_QUMOND_PUBLICATION_V1",10)
        end=records(log,"RAR_QUMOND_EVOLVE_END_V1",5)
        assert len(pub)>=2 and len(end)>=1 and np.isfinite(pub).all() and np.isfinite(end).all()
        assert np.max(abs(pub[:,5:7]))<=1e-9 and np.max(abs(pub[:,7]))<=1e-12
        assert np.all(pub[:,9]>0) and end[0,0]==0 and end[0,2]>end[0,1]
        result.update(force_rms_code=pub[:,9].tolist(),max_relative_solver_residual=float(np.max(abs(pub[:,5:7]))))
    return result


if __name__=="__main__":
    print(json.dumps(audit(sys.argv[1],Path(sys.argv[2]) if len(sys.argv)==3 else None),indent=2,allow_nan=False))
