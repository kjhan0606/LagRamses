"""Paired endpoint sensitivity to the LCDM gravity work update on the same mesh."""
import json
from pathlib import Path

import h5py
import numpy as np
from lcdm_g205_spatial_refinement_z49 import CHILD_BITS, grid_parent_coordinates
from peak_oct_energy import energy
from ramses_snapshot_units import physical_units, M_PER_KPC

def fields(label):
    root=Path(label)
    info=json.loads((root/"summary.json").read_text())
    meta=info["saved"]
    assert info["steps"]==28 and info["leaves"]==256**3
    path=root/"output_00001/data_00001.h5"
    units=physical_units(path, meta["aexp"], meta["boxlen_ini"], meta["h0"], meta["omega_m"])
    vunit=units.box_kpc*M_PER_KPC/units.time_seconds/1000
    gas=np.full((256,256,256,5),np.nan)
    with h5py.File(path) as h:
        amr=h["amr/level_8"]
        hydro=h["hydro/level_8"]
        for start in range(0,128**3,65536):
            sl=slice(start,start+65536)
            grid=grid_parent_coordinates(np.column_stack([amr[f"xg_{j}"][sl] for j in (1,2,3)]),8)
            xyz=(2*grid[:,None,:]+CHILD_BITS).reshape(-1,3)
            gas[tuple(xyz.T)]=np.column_stack([hydro[f"uold_{j}"][8*start:8*sl.stop] for j in range(1,6)])
    assert np.isfinite(gas).all()
    gas=gas.reshape(-1,5)
    rho=gas[:,0]
    assert rho.min()>0
    gas[:,1:4]/=rho[:,None]
    gas[:,4]=gas[:,4]/rho-.5*np.sum(gas[:,1:4]**2,axis=1)
    assert gas[:,4].min()>0
    gas[:,1:4]*=vunit
    # T/mu for an ideal monatomic gas, hydrogen mass in kg and SI Boltzmann constant.
    gas[:,4]*=(2/3)*vunit**2*1e6*1.6735575e-27/1.380649e-23
    return gas

probe=json.loads(Path("lwork/probe.json").read_text())
assert probe["positive_after_kicks"] and len(probe["budgets"])==28
out={}
for label in ("llegacy","lwork"):
    row=out[label]=energy(label)
    gas=fields(label)
    row["mass_mean_T_over_mu_K"]=np.average(gas[:,4],weights=gas[:,0])
    row["volume_T_over_mu_K_p01_p50_p99"]=np.percentile(gas[:,4],[1,50,99]).tolist()
    if label=="llegacy":
        old=gas
np.testing.assert_allclose(out["lwork"]["a"],out["llegacy"]["a"],rtol=1e-12)
ratio=gas[:,4]/old[:,4]
out["paired"]=dict(
    rms_velocity_change_kms=np.sqrt(np.mean(np.sum((gas[:,1:4]-old[:,1:4])**2,axis=1))),
    rms_contrast_change=np.std(gas[:,0]/gas[:,0].mean()-old[:,0]/old[:,0].mean()),
    fraction_cells_T_over_mu_change_gt_10pct=np.mean(abs(ratio-1)>.1),
    T_over_mu_ratio_p01_p50_p99=np.percentile(ratio,[1,50,99]).tolist(),
    min_pre_cooling=min(probe[f"{i}_4"]["minimum"] for i in range(28)),
    max_abs_source_residual=np.max(np.abs([r["residual"] for r in probe["budgets"]]),axis=0).tolist())
print(json.dumps(out,indent=2,allow_nan=False))
