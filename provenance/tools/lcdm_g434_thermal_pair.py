"""Match the z99 thermal initialization to the completed adiabatic reader."""
import argparse
import json
import math
from pathlib import Path


def settings(reference, current, metal=False):
    if metal:
        if reference.count("  metal=.false.\n")!=1:
            raise ValueError("Unexpected reference metal settings")
        reference = reference.replace("  metal=.false.\n","  metal=.true.\n")
    anchor = "  cooling=.false.\n  haardt_madau=.false.\n"
    thermal = ("  cooling=.true.\n  haardt_madau=.true.\n  cooling_method='original'\n"
               "  cooling_varmax=4.0d0\n  J21=0.0d0\n  z_reion=8.5d0\n")
    if reference.count(anchor)!=1 or reference.replace(anchor,thermal)!=current:
        raise ValueError("Run settings differ outside the thermal operator")


def friedmann_reference(delta_tau, hubble_time_myr):
    """Enclose the flat Group 434 trajectory for the same code-time interval."""
    om = .3149999976158142
    ol = 1 - om
    # Header check allows a fractional deviation of 1e-7 at z=99.
    starts = [.01*(1-1.e-7), .01*(1+1.e-7)]
    # u = 1/sqrt(a) gives du/dtau = -sqrt(om + ol*a**3)/2.
    # On a <= .02, constant lower and upper rates bracket the trajectory.
    rates = [.5*math.sqrt(om), .5*math.sqrt(om+ol*.02**3)]
    if not 0 < delta_tau[0] <= delta_tau[1] or not hubble_time_myr > 0:
        raise ValueError("Invalid Friedmann interval")
    ends = []
    elapsed = []
    for start, rate, dt in zip(starts, rates, delta_tau):
        u = 1/math.sqrt(start)
        v = u-rate*dt
        if not v >= 1/math.sqrt(.02):
            raise ValueError("Outside early-time Friedmann bracket")
        ends.append(v**-2)
        # Integral of a**2 dtau along the bounding trajectory, in Myr.
        elapsed.append(hubble_time_myr*dt*(u*u+u*v+v*v)/(3*(u*v)**3))
    return dict(code_duration=delta_tau, end_aexp=ends, proper_time_Myr=elapsed)


def duration_bounds(ticks):
    """Bound endpoint-rule durations implied by the printed z99 clocks."""
    if len(ticks) != 9:
        raise ValueError("Expected eight fine intervals and a terminal clock")

    def interval(value, digits):
        x = float(value)
        if not math.isfinite(x) or not x:
            raise ValueError("Invalid clock")
        # update_time format 888 uses 1P scientific notation.
        half = .5 * 10**(math.floor(math.log10(abs(x))) - digits)
        return (x-half, x+half)

    times = [interval(row[1], 5) for row in ticks]
    scales = [interval(row[3], 3) for row in ticks]
    steps = [interval(row[2], 3) for row in ticks[:-1]]
    if not scales[0][0] <= .01 <= scales[0][1]:
        raise ValueError("Expected z=99 start")
    low, high = times[0]
    for i, (lo, hi) in enumerate(steps):
        if lo <= 0 or scales[i][1] >= scales[i+1][0]:
            raise ValueError("Invalid step or expansion")
        low = max(times[i+1][0], low+lo)
        high = min(times[i+1][1], high+hi)
        if low > high:
            raise ValueError("Printed fine durations disagree with clock endpoints")

    # Same length and H0 convention as the pinned units.f90.
    hubble_time_myr = 3.08e24 / (67.36000061035156*1.e5) / (365.25*86400*1.e6)
    durations = {}
    trapezoid = {}
    for level, stride in ((12, 1), (11, 2), (10, 4), (9, 8), (8, 8)):
        durations[level] = [
            hubble_time_myr * math.fsum(
                dt[side] * scales[stride*(i//stride+1)][side]**2
                for i, dt in enumerate(steps))
            for side in (0, 1)]
        trapezoid[level] = [
            hubble_time_myr * math.fsum(
                dt[side] * (scales[stride*(i//stride)][side]**2 +
                            scales[stride*(i//stride+1)][side]**2)/2
                for i, dt in enumerate(steps))
            for side in (0, 1)]
    # The elapsed code time must satisfy both the summed step lengths
    # and the difference of the two printed clocks.
    dt_min = max(low-times[0][1], math.fsum(dt[0] for dt in steps))
    dt_max = min(high-times[0][0], math.fsum(dt[1] for dt in steps))
    reference = friedmann_reference([dt_min, dt_max], hubble_time_myr)
    a_lo, a_hi = reference["end_aexp"]
    reference["end_overlaps_printed_aexp"] = a_hi >= scales[-1][0] and a_lo <= scales[-1][1]
    proper = reference["proper_time_Myr"]
    reference["endpoint_over_proper_minus_one"] = {
        level: [bounds[i]/proper[1-i]-1 for i in (0, 1)]
        for level, bounds in durations.items()}
    reference["trial_trapezoid_over_proper_minus_one"] = {
        level: [bounds[i]/proper[1-i]-1 for i in (0, 1)]
        for level, bounds in trapezoid.items()}
    return dict(endpoint_duration_Myr=durations, friedmann=reference,
                base_over_finest_minus_one=[durations[8][i]/durations[12][1-i]-1 for i in (0, 1)])


def audit_clocks(log, summary):
    """Match post-recursion cooling to the fine clocks and cuRamses units."""
    from lcdm_g434_metal_pair import clocks, cooling_mesh
    from lcdm_g434_density_floor_summary import MSUN_G
    thermal = summary["thermal"]
    calls = thermal["budget"]["calls"]
    cooling_mesh(calls)
    ticks = clocks(log)
    if len(ticks)!=9 or thermal["coarse_table_updates"]!=1:
        raise ValueError("Expected one coarse step with eight fine intervals")
    # scale_l / scale_t = 100 km/s * (Lbox in Mpc/h) / a.
    mass = summary["mass_unit_msun"]*MSUN_G
    velocity = 1.e7*summary["cosmology"]["box_h_inv_Mpc"]
    end = 0
    previous = (float(ticks[0][1]),float(ticks[0][3]))
    errors = []
    for call in calls:
        t,a = call["time_code"],call["aexp"]
        if call["level"]==12:
            end += 1
            if not (t>previous[0] and a>previous[1]):
                raise ValueError("Non-increasing fine cooling clock")
            previous = (t,a)
        # update_time writes t and a before advancing, so the end of
        # interval i is printed at the start of interval i+1.
        tick = ticks[end]
        if (call["step"]!=0 or (t,a)!=previous
                or float(f"{t:.5E}")!=float(tick[1])
                or float(f"{a:.3E}")!=float(tick[3])):
            raise ValueError("Cooling call and fine step disagree")
        expected = mass*(velocity/a)**2
        error = call["energy_unit_erg"]/expected-1.
        # Rounded cosmology in the Group 434 header versus full IC values.
        if not abs(error)<1.e-5:
            raise ValueError("Incorrect cosmological cooling energy unit")
        errors.append(abs(error))
    return dict(duration_bounds=duration_bounds(ticks),fine_intervals=end,checked_calls=len(calls),final_aexp=previous[1],
                max_abs_relative_unit_error=max(errors))


def paired(reference, current, summary):
    if reference["levels"] != current["levels"] or summary["status"]!="detailed":
        raise ValueError("Changed initial gas densities, leaf counts or corrections")
    budget = summary["thermal"]["budget"]
    if budget["nonfinite_updates"]:
        raise ValueError("Nonfinite source update")
    rows = []
    for level in range(8,13):
        calls = [r for r in budget["calls"] if r["level"]==level]
        updates = sum(r["leaf_updates"] for r in calls)
        if updates<=0:
            raise ValueError(f"Missing thermal updates on level {level}")
        def energy(name):
            return math.fsum(r[name+"_code"]*r["energy_unit_erg"] for r in calls)
        pos,neg,stored = map(energy,("heating_rhs","cooling_rhs","committed_energy"))
        rows.append(dict(level=level,calls=len(calls),leaf_updates=updates,
                         net_source_erg=pos-neg,stored_change_erg=stored,
                         stored_minus_source_erg=stored-(pos-neg)))
    return dict(baseline_job=1746923,matched_initial_density=True,levels=rows,
                initial_T_over_mu_K=summary["thermal"]["initial_T_over_mu_K"],
                scope="Net thermal increments, including repeated updates, before reionization.")


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("root",type=Path)
    parser.add_argument("--settings",action="store_true")
    parser.add_argument("--metal",action="store_true")
    args = parser.parse_args()
    settings((args.root/"baseline.nml").read_text(),(args.root/"effective.nml").read_text(),
             metal=args.metal)
    if not args.settings:
        data = [json.loads((args.root/name).read_text()) for name in
                ("baseline_density.json","reader_density_check.json","density_floor_summary.json")]
        audit = audit_clocks((args.root/"run.log").read_text(),data[-1])
        print(json.dumps(dict(paired(*data),metal_enabled=args.metal,clock_audit=audit),
                         indent=2,allow_nan=False))
