"""Audit each force call and measure a DDO 154 disc on a common time grid."""
import json
import sys
from pathlib import Path
import numpy as np
import iv_live as live
from iv_account import audit
from iv_layer import profile


def expected(tag, t):
    if tag=="cycle":
        # Independent continuous time expression for the three passes.
        y = np.minimum(3.*t/10.,3.)
        x = np.where(y<=1.,y,np.where(y<=2.,2.-y,y-2.))
        return .003+.027*x*x*(3.-2.*x)
    span = dict(weak=None, slow=10., fast=2.)[tag]
    if span is None:
        return np.full_like(t, .003)
    x = np.clip((t-(10.-span))/span, 0., 1.)
    return .003+.027*(3*x**2-2*x**3)


def check_cycle(steps, actual=None):
    assert steps in (200,400)
    t = np.linspace(0.,20.,steps+1)
    ramp = expected("slow",t)
    cycle = expected("cycle",t) if actual is None else actual
    np.testing.assert_allclose(cycle,expected("cycle",t),atol=1.e-15,rtol=0)
    # Compare both the left samples and the quadrature endpoints.
    np.testing.assert_allclose(np.sort(cycle[:-1]),np.sort(ramp[:-1]),atol=1.e-15,rtol=0)
    np.testing.assert_allclose(cycle[steps//2:],ramp[steps//2:],atol=1.e-15,rtol=0)
    np.testing.assert_allclose(np.sum((cycle[1:]+cycle[:-1])*.5*np.diff(t)),.465,rtol=1.e-13)
    assert np.min(np.diff(cycle))<0 and np.min(np.diff(ramp))>=0


def main(stage, old):
    tag, steps = Path("history.in").read_text().split()
    steps = int(steps)
    assert steps in (200,400) and stage in ("first","20myr")
    last = 1 if stage == "first" else steps
    calls = np.array([line.split()[1:] for line in Path("run.log").read_text().splitlines()
                      if line.strip().startswith("IV_RAMP ")],dtype=float)
    assert calls.shape == (last+1,5) and np.isfinite(calls).all()
    idx, clock, raw, cfl, dt = calls.T
    np.testing.assert_array_equal(idx, np.arange(last+1))
    myr = clock*live.UNIT_T/live.MYR
    field = raw/1.2e-8
    np.testing.assert_allclose(myr,idx*20./steps,rtol=1.e-12,atol=1.e-13)
    np.testing.assert_allclose(field,expected(tag,myr),rtol=1.e-12,atol=1.e-15)
    if tag=="cycle":
        for n in (200,400):
            check_cycle(n,field if n==last else None)
    np.testing.assert_allclose(dt*live.UNIT_T/live.MYR,20./steps,rtol=1.e-11)
    assert np.all(dt<=cfl)
    # The last solve follows the dump and has no subsequent hydro update.
    live.FIELDS[tag] = float(field[-1])
    live.verify(tag,stage,initial_model="weak")
    report = json.loads(Path("report.json").read_text())
    assert report["step"]==last
    np.testing.assert_allclose(report["time_myr"],myr[-1],rtol=1.e-12)
    read = lambda p: np.loadtxt(p,delimiter=",",skiprows=1)
    np.testing.assert_allclose(read("initial.csv"),read(old),rtol=1.e-10,atol=1.e-18)
    layer = profile(tag,"final")
    gas = live.read_live_fields("output_00001/data_00001.h5",tag)[0]
    audit(gas,layer,(idx,myr,field))
    rho = gas[0]
    p = (2./3.)*(gas[4]-.5*np.sum(gas[1:4]**2,axis=0)/rho)
    for row, r in zip(layer,live.R,strict=True):
        select = abs(live.S*live.BOX_KPC-r)<live.RING_WIDTH/2
        row["gas_mass_code"] = rho[select].sum()*live.DX**3
        row["pressure_code"] = p[select].mean()
        row["pressure_over_density_kms2"] = p[select].sum()/rho[select].sum()*live.UNIT_V**2
    Path("layer.json").write_text(json.dumps(layer,allow_nan=False,indent=2)+"\n")
    np.savetxt("calls.csv",np.c_[idx,myr,field,cfl*live.UNIT_T/live.MYR,dt*live.UNIT_T/live.MYR],
               header="step,time_myr,field_a0,cfl_myr,dt_myr",delimiter=",",comments="")
    report.update(initial_a0=float(field[0]),branch=tag,min_cfl_margin=float(np.min(cfl/dt)),
                  sample_steps=steps,applied_a0_myr_left=float(np.dot(field[:-1],np.diff(myr))))
    Path("report.json").write_text(json.dumps(report,allow_nan=False,indent=2)+"\n")


if __name__=="__main__":
    main(*sys.argv[1:])
