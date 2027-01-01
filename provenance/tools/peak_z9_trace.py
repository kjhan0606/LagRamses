"""Resolve rounding of the first kick from binary64 inputs at each recorded minimum."""
from fractions import Fraction as F
import json
import math
from pathlib import Path
import sys


def thermal(state):
    rho, *p, energy = state
    return energy - sum(x*x for x in p)/(2*rho)


def close(a,b):
    return abs(a-b) <= max(F("1e-22"),F("1e-8")*max(abs(a),abs(b)))


def evaluate(before, after, e2, e3, *, expected_dt=.02125):
    assert len(before)==18 and len(after)==5
    assert all(map(math.isfinite, before+after+[e2,e3]))
    vals = list(map(F,before))
    dt = vals[0]
    assert dt == F(expected_dt)
    h = [x*dt/2 for x in vals[1:4]]
    old, flux, pred = vals[4:8], vals[8:13], vals[13:]
    actual = list(map(F,after))
    assert flux[0]==pred[0]==actual[0]>0 and old[0]>0
    impulse = [old[0]*v for v in h]
    work = sum(v*p for v,p in zip(h,old[1:],strict=True))+old[0]*sum(v*v for v in h)/2
    assert work == sum(v*(p+i/2) for v,p,i in zip(h,old[1:],impulse,strict=True))
    exact = [flux[0],*[v+i for v,i in zip(flux[1:4],impulse,strict=True)],flux[-1]+work]
    ref = thermal(exact)
    assert ref>0 and min(e2,e3)>0
    # Check that the minima are consistent with the logged conserved states.
    # The bound accounts for binary64 evaluation of the kinetic term only.
    for state, recorded in ((pred,e2),(actual,e3)):
        assert thermal(state)>0
        assert abs(F(recorded)-thermal(state)) <= F(16,2**52)*abs(state[-1])
    unit = F(math.ulp(float(exact[-1])))
    ep,ea = thermal(pred),thermal(actual)
    shared = thermal([*actual[:-1], exact[-1]])
    # Bound rounding in the half-step factor, impulse, and momentum sum.
    gamma = F(4, 2**53 - 4)
    momentum_matches_kick = all(
        abs(committed - ideal) <= gamma * (abs(base) + abs(change))
        for committed, ideal, base, change in zip(actual[1:4], exact[1:4], flux[1:4], impulse, strict=True))
    return dict(exact_thermal=float(ref),prediction_energy_error_ulps=float((pred[-1]-exact[-1])/unit),
                stored_energy_error_ulps=float((actual[-1]-exact[-1])/unit),
                same_momentum=pred[1:4]==actual[1:4],stored_nearest_energy=actual[-1]==F(float(exact[-1])),
                stored_vs_exact_thermal=float(ea-ref),predicted_vs_exact_thermal=float(ep-ref),
                storage_error_close=close(ea,ref),prediction_error_close=close(ep,ref),
                thermal_at_committed_momentum=float(shared), momentum_matches_kick=momentum_matches_kick,
                stored_close_to_common_thermal=shared>0 and close(ea, shared) and close(F(e3), shared),
                adjacent_to_exact_energy=all(abs(state[-1]-exact[-1])<=unit for state in (pred, actual)),
                inferred_delta=float(ea-ep),measured_delta=e3-e2,
                evaluation_delta=float(F(e3)-ea-F(e2)+ep),
                original_pass=math.isclose(e2,e3,rel_tol=1e-8,abs_tol=1e-22))


def certify_roundoff(before, after, predicted, stored, dt):
    """Check the stored minimum and explain the difference from the predicted minimum."""
    diagnosis = evaluate(before, after, predicted, stored, expected_dt=dt)
    prediction_energy, stored_energy = before[-1], after[-1]
    if (not diagnosis["same_momentum"] or not diagnosis["momentum_matches_kick"]
            or not diagnosis["stored_close_to_common_thermal"] or not diagnosis["adjacent_to_exact_energy"]
            or prediction_energy == stored_energy
            or math.nextafter(prediction_energy, stored_energy) != stored_energy
            or F(stored) - F(predicted) != F(stored_energy) - F(prediction_energy)):
        raise ValueError("First-kick discrepancy exceeds the independently verified rounding")
    return diagnosis


def check_roundoff(failures, steps, dt):
    """Certify only first-kick failures with operands for the same leaf."""
    explained = []
    for rank in sorted({row[1] for row in failures}):
        trace = read(Path(f"rank_{rank}.log"), rank, steps, True)
        for step, _, a, b, left, right, _, _, i, j in (row for row in failures if row[1] == rank):
            if (a, b) != (2, 3) or i != j or trace[step, "2"] != (i, left) or trace[step, "3"] != (j, right):
                raise ValueError(f"Unpaired thermal discrepancy on rank {rank} at step {step}")
            ip, before = trace[step, "Z9_PREDICT"]
            ia, after = trace[step, "Z9_STORED"]
            if i != ip or j != ia:
                raise ValueError(f"Different traced leaf on rank {rank} at step {step}")
            try:
                diagnosis = certify_roundoff(before, after, left, right, dt)
            except (AssertionError, ValueError) as error:
                raise ValueError(f"Unverified thermal discrepancy on rank {rank} at step {step}") from error
            explained.append(dict(rank=rank, step=step, cell=i, **diagnosis))
    return explained


def read(path,rank,steps,traced):
    result = {}
    with path.open() as stream:
        for line in stream:
            if not line.startswith(("PEAK_EINT_STAGE ","Z9_PREDICT ","Z9_STORED ")):
                continue
            tag,cpu,k,*parts = line.split()
            k = int(k)
            assert int(cpu)==rank+1 and 0<=k<steps
            if tag=="PEAK_EINT_STAGE":
                assert len(parts)==7 and int(parts[0])==8 and int(parts[2])==2**20
                if parts[1] not in ("2","3"):
                    continue
                assert int(parts[3])==0 and float(parts[-1])==0 and float(parts[-2])>0
                key = (k,parts[1])
                value = (int(parts[4]),float(parts[5]))
            else:
                assert traced
                key = (k,tag)
                value = (int(parts[0]),list(map(float,parts[1:])))
            assert key not in result
            result[key] = value
    assert len(result)==steps*(4 if traced else 2)
    return result


def run(reference,steps):
    report = dict(steps=steps,rank_steps=16*steps,unpaired=0,changed_minima=0,previous_failures=0,
                  repeated_failures=0,errors=[],maximum={},outside={},examples=[])
    for rank in range(16):
        path = Path(f"rank_{rank}.log")
        old = read(reference/path,rank,steps,False)
        new = read(path,rank,steps,True)
        for k in range(steps):
            i,e2 = new[k,"2"]
            j,e3 = new[k,"3"]
            ip,pre = new[k,"Z9_PREDICT"]
            ia,post = new[k,"Z9_STORED"]
            assert i==ip and j==ia
            equal = all(new[k,s]==old[k,s] for s in ("2","3"))
            report["changed_minima"] += int(not equal)
            failed = not math.isclose(old[k,"2"][1],old[k,"3"][1],rel_tol=1.e-8,abs_tol=1.e-22)
            report["previous_failures"] += int(failed)
            report["repeated_failures"] += int(failed and equal)
            if i!=j:
                report["unpaired"] += 1
                continue
            diag = evaluate(pre,post,e2,e3)
            for key in ("prediction_energy_error_ulps","stored_energy_error_ulps","evaluation_delta",
                        "stored_vs_exact_thermal","predicted_vs_exact_thermal"):
                report["maximum"][key] = max(report["maximum"].get(key,0.),abs(diag[key]))
            for key in ("prediction_error_close","storage_error_close","same_momentum","stored_nearest_energy"):
                report["outside"][key] = report["outside"].get(key,0)+int(not diag[key])
            row = dict(rank=rank,step=k,cell=i,prediction=e2,stored=e3,original_same=equal,
                       before=pre,after=post,**diag)
            if failed or not diag["original_pass"]:
                report["errors"].append(row)
            if rank==0 and k==0:
                report["examples"].append(row)
    Path("rounding.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    assert not report["unpaired"]
    if steps==2:
        assert not report["errors"] and not report["outside"]["storage_error_close"]
        assert not report["outside"]["prediction_error_close"]
    else:
        assert steps==2896 and report["previous_failures"]==12


def checks():
    # Nonzero impulse with exactly soluble work. The old and post-flux masses differ.
    dt = .02125
    h = F(dt)*2
    work = h/4+h*h
    before = [dt,4.,0.,0.,2.,.25,0.,0.,1.,.125,0.,0.,1.]
    actual = [1.,float(F(1,8)+2*h),0.,0.,float(1+work)]
    e = float(thermal(list(map(F,actual))))
    value = evaluate(before+actual,actual,e,e)
    assert value["stored_nearest_energy"] and value["original_pass"]
    # One binary64 unit in total energy is large for very cold gas with bulk motion.
    exact = [2.,2.**-9,0.,0.,2.**-20+2.**-47]
    perturbed = exact.copy()
    perturbed[-1] = math.nextafter(exact[-1],math.inf)
    before = [dt,0.,0.,0.,2.,2.**-9,0.,0.]+exact
    value = evaluate(before+perturbed,exact,2.**-47+2.**-72,2.**-47)
    assert value["prediction_energy_error_ulps"]==1 and value["stored_energy_error_ulps"]==0
    assert not value["original_pass"] and not value["prediction_error_close"] and value["storage_error_close"]


if __name__=="__main__":
    checks()
    run(Path(sys.argv[1]),int(sys.argv[2]))
