"""Extend the one- and two-fluid GR control to the level-13 diagonal Nyquist."""
import csv
import json
from pathlib import Path

import camb
import numpy as np
from scipy.interpolate import CubicSpline

H = .6736
FB = .0493017/.315
KMIN = 2*np.pi/25
AXIS = np.pi*8192/25
CORNER = np.sqrt(3)*AXIS


def generate(sampling):
    p = camb.CAMBparams()
    p.set_cosmology(H0=67.36, ombh2=.0493017*H**2, omch2=(.315-.0493017)*H**2,
                    omk=0., tau=.0544, TCMB=2.7255, mnu=0., num_massive_neutrinos=0, nnu=3.046)
    p.InitPower.set_params(ns=.965, As=2.1e-9)
    p.WantTransfer = True
    p.set_matter_power(redshifts=[99.,49.,0.], kmax=1400., k_per_logint=sampling)
    p.NonLinear = camb.model.NonLinear_none
    result = camb.get_results(p)
    redshifts = list(result.transfer_redshifts)
    td = result.get_matter_transfer_data()
    for z in (49,99):
        data = td.transfer_data[:,:,redshifts.index(z)].T
        assert data.shape[1]==13 and np.isfinite(data).all()
        assert data[0,0] <= KMIN and data[-1,0]>CORNER and np.all(np.diff(data[:,0])>0)
        np.savetxt(f"products/transfer_z{z}_{sampling}.dat", data, fmt="%.9e",
                   header=f"GR LCDM CAMB {camb.__version__} z={z} k_per_logint={sampling} kmax=1400 Mpc^-1")
    return dict(sampling=sampling, sigma8_z0=float(result.get_sigma8_0()),
                kmax_h_mpc=float(data[-1,0]),rows=len(data))


def fields(table):
    values = {name:table[:,i] for name,i in zip(
        ("cdm_density","gas_density","total_density","cdm_velocity","gas_velocity"),(1,2,6,10,11))}
    values["total_velocity"] = (1-FB)*values["cdm_velocity"] + FB*values["gas_velocity"]
    np.testing.assert_allclose(values["total_density"],
        (1-FB)*values["cdm_density"] + FB*values["gas_density"],rtol=2e-6,atol=0)
    return values


def interpolate(table,values,k):
    if np.any(values<=0):
        raise ValueError("Cannot validate positive log interpolation")
    return np.exp(CubicSpline(np.log(table[:,0]),np.log(values),
                              bc_type="natural",extrapolate=False)(np.log(k)))


def check(z):
    fine = np.loadtxt(f"products/transfer_z{z}_200.dat")
    coarse = np.loadtxt(f"products/transfer_z{z}_100.dat")
    old = np.loadtxt(f"reference_z{z}.dat")
    rows = []
    for tag,table,edges in (("sampling",coarse,[KMIN,32,128,CORNER/2,AXIS,old[-1,0],CORNER]),
                            ("previous",old,[KMIN,32,128,CORNER/2,AXIS,old[-1,0]])):
        assert np.all(np.diff(edges)>0)
        trial = fields(table)
        for field,v in fields(fine).items():
            for lo,hi in zip(edges,edges[1:]):
                k = np.geomspace(lo,hi,1025)
                ratio = interpolate(table,trial[field],k)/interpolate(fine,v,k)
                rows.append(dict(z=z,comparison=tag,field=field,kmin=lo,kmax=hi,
                                 max_fractional_amplitude_error=max(abs(ratio-1)),
                                 max_fractional_power_error=max(abs(ratio**2-1))))
    return rows


if __name__=="__main__":
    assert camb.__version__=="1.6.5"
    stats = [generate(n) for n in (100,200)]
    rows = check(49)+check(99)
    with Path("products/checks.csv").open("x",newline="") as f:
        w=csv.DictWriter(f,fieldnames=rows[0],lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    errors = {tag:max(r["max_fractional_power_error"] for r in rows if r["comparison"]==tag)
              for tag in ("previous","sampling")}
    report = dict(camb=camb.__version__,axis_h_mpc=AXIS,corner_h_mpc=CORNER,
                  tables=stats,max_fractional_power_error=errors,
                  scope="GR LCDM only. Interpolation and table overlap, no MUSIC normalization or IC realization.")
    Path("products/report.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    assert max(errors.values()) < .01
