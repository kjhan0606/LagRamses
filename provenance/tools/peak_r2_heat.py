"""Compare the cooling increments over one step with common endpoints in expansion."""
from pathlib import Path
import re
import json
import numpy as np
from scipy.integrate import solve_ivp
from check_qumond_cosmo_step import records


def proper(dt,om,a):
    # Same rounded Mpc as units.f90 and single-precision GRAFIC cosmology.
    h0 = float(np.float32(67.36))
    om,ol = float(np.float32(om)),float(np.float32(1-om))
    def rhs(t,y):
        x = y[0]
        return [x**3*np.sqrt(om/x**3+(1-om-ol)/x**2+ol),x*x]
    sol = solve_ivp(rhs,(0.,dt),[float(np.float32(.01)),0.],rtol=1e-12,atol=1e-18)
    assert sol.success
    x,time = sol.y[:,-1]
    np.testing.assert_allclose(x,a,rtol=2.e-6,atol=0)
    sec = time*3.08e24/(h0*1e5)
    assert float(np.float32(.01))**2*dt < time < a*a*dt
    return x,sec


def check(mode,b):
    q = b=="q"
    path = Path(mode)/b
    log = (path/("rank_0.log" if q else "run.log")).read_text()
    info = json.loads((path/"summary.json").read_text())
    a = info["final_a"]
    start, = re.findall(r"Starting with T/mu \(K\)\s*=\s*(\S+)",log)
    box, = re.findall(r"box size=\s*(\S+) h-1 Mpc",log)
    assert float(box)==100.
    assert 0 < float(start) < 1.e4
    label = "RAR_GLOBAL_INVENTORY_V"+("2" if q else "1")
    log = re.sub(label+r"\s*",label,log)
    before,after = [records(log,label+stage+"_cooling",36 if q else 33) for stage in ("before","after")]
    assert before.shape==after.shape and np.isfinite(before).all() and np.isfinite(after).all()
    energy = 9 if q else 7
    np.testing.assert_allclose(before[:,:energy],after[:,:energy],rtol=1e-11,atol=1.e-18)
    np.testing.assert_allclose(before[:,2 if q else 1],a,rtol=1.e-12)
    mass = before[:,5 if q else 3]
    np.testing.assert_allclose(mass,info["gas_mass"],rtol=1e-10)
    dm = after[:,9 if q else 7]-before[:,9 if q else 7]
    rate_clock = discrepancy = rhs_error = inventory_pass = None
    expected = list(range(8,15 if mode=="compact" else 12))
    if q:
        dt = info["dt"]
        levels = before[:,3].astype(int)
        assert sorted(levels)==expected
        np.testing.assert_allclose(after[:-1,9],before[1:,9],rtol=1.e-12,atol=0)
    else:
        assert len(before)==1
        clocks = re.findall(r"\[RAR_FRW_CLOCK\] level=(\d+) end=\s*\S+ dt=\s*(\S+) seconds=\s*(\S+)",log)
        ix,times,sec = np.asarray(clocks,float).T
        assert sorted(ix)==expected
        commits = re.findall(r"\[RAR_COOLING_LEVEL\] level=(\d+) .*?nonfinite_cells=0 .*?committed_energy_code=\s*(\S+)",log)
        level,committed = np.asarray(commits,float).T
        assert sorted(level)==expected and committed.sum()>0
        discrepancy = dm.sum()/committed.sum()-1.
        inventory_pass = bool(abs(discrepancy)<1.e-4)
        rates = re.findall(r"\[RAR_COOLING_LEVEL\] level=(\d+) .*?heating_rhs_code=\s*(\S+) cooling_rhs_code=\s*(\S+)",log)
        lev,heat,cool = np.asarray(rates,float).T
        np.testing.assert_array_equal(lev,level)
        assert np.all(heat>0) and np.all(cool==0)
        rhs_error = committed.sum()/heat.sum()-1.
        np.testing.assert_allclose(committed,heat-cool,rtol=1.e-7,atol=0)
        dt = times[0]
        np.testing.assert_allclose(times,dt,rtol=1.e-11,atol=0)
        rate_clock = sec[0]
        np.testing.assert_allclose(sec,rate_clock,rtol=1.e-11,atol=0)
    calc,seconds = proper(dt,.0493017 if q else .315,a)
    if rate_clock is not None:
        np.testing.assert_allclose(rate_clock,seconds,rtol=2.e-6,atol=0)
    # Use the hydro cooling operator only. Its update leaves velocities unchanged.
    cgs = float(np.sum(dm/mass))*(1.e9/a)**2
    inventory_cgs = cgs
    if not q:
        cgs = committed.sum()/mass[0]*(1.e9/a)**2
    change = cgs*(2/3)*1.66e-24/1.38062e-16
    return dict(a=a,integrated_a=calc,dt=dt,integrated_seconds=seconds,logged_seconds=rate_clock,
                starting_T_over_mu=float(start),energy_change_per_gram=cgs,
                mean_delta_T_over_mu=change,rate_erg_g_s=cgs/seconds,
                relative_mismatch_to_committed=discrepancy,
                inventory_pass_1e_minus_4=inventory_pass,inventory_erg_g=inventory_cgs,
                source="global_inventory" if q else "cell_increments",
                committed_vs_rhs=rhs_error,
                cancellation_ratio=float(abs(dm.sum())/np.abs(dm).sum()) if dm.any() else None)


results = {}
for mode in ("compact","wide"):
    q,l = check(mode,"q"),check(mode,"l")
    np.testing.assert_allclose(q["a"],l["a"],atol=0,rtol=1.e-12)
    results[mode] = dict(q=q,l=l,proper_ratio=q["integrated_seconds"]/l["integrated_seconds"])
print(json.dumps(results,indent=2,allow_nan=False))
