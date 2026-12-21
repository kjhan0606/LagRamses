"""Check matched checkpoint decks and expansion bounds before extending a zoom."""
import json
import math
import os
from pathlib import Path
import re
import sys

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

from zoom_resume import prepare, overlap


def read(path):
    return json.loads(path.read_text())


def clock(omega, cap):
    # RAMSES d a/d tau = a^3 H(a)/H0. Set tau=0 at a=1.
    def elapsed(a):
        return quad(lambda u: 1/math.sqrt(u**3*(omega+(1-omega)*u**3)),
                    .01,a,epsabs=1e-12,epsrel=1e-12)[0]
    ceiling = {str(n):brentq(lambda a: elapsed(a)-n*cap,.01,1) for n in (160,320,480,620,621)}
    floors = {str(z):math.ceil(elapsed(1/(1+z))/cap) for z in (49,39,9,0)}
    return ceiling,floors


def assignments(text):
    return dict((k.lower(),v.strip()) for k,v in
                re.findall(r'^\s*(\w+)\s*=\s*([^!\n]*)',text,re.M))


def verify(base):
    out=Path.cwd()
    first=base/"runs/g451_first_q_1801737"
    cap=float(re.search(r"RAR_QUMOND_EVOLVE_DT=([\d.]+)",(out/"zoom_hydro_runtime.sh").read_text())[1])
    omega=float(assignments((first/"effective.nml").read_text())["omega_m"])
    amax,nmin=clock(omega,cap)
    control=base/"analysis/zoom_resume_control_1802541"
    reference=read(control/"q/epoch/summary.json")
    np.testing.assert_allclose(reference["aexp"],amax["160"],rtol=3e-5)
    result=dict(cap=cap,omega_m=omega,cap_saturated_scale_factors=amax,
                minimum_steps_continuum=nmin,steps_160_native_control_a=reference['aexp'],branches={})
    assert amax["620"] < .02 <= amax["621"]
    q_later = out/"partner621.json"
    q_later.write_text(json.dumps(dict(model="q",step=621,aexp=amax["621"])))
    q_example=out/"partner480.json"
    q_example.write_text(json.dumps(dict(model="q",step=480,aexp=amax["480"])))
    for m in ("q","l"):
        work=out/m
        work.mkdir()
        os.chdir(work)
        ref=control/m
        prior=work/"previous"
        prior.mkdir()
        partner=ref/"partner.json" if m=="l" else None
        if m=="l":
            # The archived dry run used this target. Recreate the original file.
            partner=work/"partner320.json"
            partner.write_text(json.dumps(dict(model="q",step=320,aexp=.01387312356273937)))
        p=prepare(m,ref/"epoch",partner)
        assert Path("effective.nml").read_bytes()==(ref/"effective.nml").read_bytes()
        Path("effective.nml").rename(prior/"effective.nml")
        (prior/"policy.json").write_text(json.dumps(p))
        directory=prior/"output_00002"
        directory.mkdir()
        actual=(ref/"epoch/output_00001/data_00001.h5").resolve(strict=True)
        (directory/"data_00002.h5").symlink_to(actual)
        # The step-320 schedule dry run needs metadata, not a fabricated evolved output.
        info=read(ref/"epoch/summary.json")
        info.update(step=320 if m=="q" else 355,aexp=.01387312356273937)
        (prior/"summary.json").write_text(json.dumps(info))
        policy=prepare(m,prior,q_example if m=="l" else None,2)
        assert policy["expected_new_dumps"]==1 and policy["expected_backups"]==0
        before=assignments((prior/"effective.nml").read_text())
        after=assignments(Path("effective.nml").read_text())
        assert before.keys()==after.keys()
        changed={k for k in before if before[k]!=after[k]}
        assert changed=={"nrestart","nstepmax","foutput" if m=="q" else "aout"}
        assert int(after["nrestart"])==2 and after["informat"]=='"hdf5"'
        if m=="q":
            assert int(after["foutput"])==480 and int(after["nstepmax"])==481
        else:
            assert after["match_aout"]==".true." and abs(float(after["aout"])-amax["480"])<1e-14
        result["branches"][m]=dict(changed=sorted(changed),dry_run_policy=policy)
        # Reuse a control file only to check storage and schedule arithmetic.
        # The illustrative LCDM step count is independent of the QUMOND count.
        continuation = work/"step621"
        continuation.mkdir()
        directory = work/"output_00003"
        directory.mkdir()
        (directory/"data_00003.h5").symlink_to(actual)
        (work/"policy.json").write_text(json.dumps(policy))
        info.update(step=480 if m=="q" else 527,aexp=amax["480"])
        (work/"summary.json").write_text(json.dumps(info))
        os.chdir(continuation)
        if m == "l":
            try:
                prepare(m,work,q_example,3)
            except AssertionError:
                assert not Path("effective.nml").exists()
            else:
                raise AssertionError("Accepted the previous QUMOND output")
        upcoming = prepare(m,work,q_later if m=="l" else None,3)
        final = assignments(Path("effective.nml").read_text())
        assert after.keys()==final.keys()
        assert {k for k in after if after[k]!=final[k]}==changed
        assert final["nrestart"]=="3" and final["noutput"]=="1"
        assert final["fbackup"]=="1000000000" and final["tout"]=="1.0d100"
        if m=="q":
            assert final["nstepmax"]=="622" and final["aout"]=="1.1"
            assert [i for i in range(480,622) if i%int(final["foutput"])==0]==[621]
        else:
            assert final["match_aout"]==".true." and float(final["aout"])==amax["621"]
            assert final["nstepmax"]=="1039" and final["foutput"]=="1000000000"
        result["branches"][m]["step621_dry_run_policy"]=upcoming
        os.chdir(out)
        directory = continuation/"output_00004"
        directory.mkdir()
        (directory/"data_00004.h5").symlink_to(actual)
        (continuation/"policy.json").write_text(json.dumps(upcoming))
        info.update(step=621 if m=="q" else 690,aexp=amax["621"])
        (continuation/"summary.json").write_text(json.dumps(info))
        fixed = work/"z39"
        fixed.mkdir()
        os.chdir(fixed)
        if m == "l":
            try:
                prepare(m, continuation, q_example, 4, .025)
            except AssertionError:
                assert not Path("effective.nml").exists()
            else:
                raise AssertionError("Accepted an unmatched starting epoch")
        plan = prepare(m, continuation, q_later if m=="l" else None, 4, .025)
        new = assignments(Path("effective.nml").read_text())
        assert new["nrestart"] == "4" and new["noutput"] == "1"
        assert new["foutput"] == new["fbackup"] == "1000000000"
        assert new["match_aout"] == ".true." and float(new["aout"]) == .025
        assert int(new["nstepmax"]) == info["step"] + 512
        allowed = {"nrestart","nstepmax","foutput","match_aout","aout"}
        assert {k:v for k,v in final.items() if k not in allowed} == {
            k:v for k,v in new.items() if k not in allowed}
        result["branches"][m]["z39_dry_run_policy"] = plan
        os.chdir(out)
    fixture = base/"runs/zoom_q_aout_1804858"
    result["scheduled_restart"] = overlap(
        "q", (fixture/"fresh/rank_0.log").read_text(), (fixture/"restart/rank_0.log").read_text(),
        fixture/"fresh/output_00001/data_00001.h5", stopped_at_output=True)
    result["first_step_runtime_scenarios"]=[]
    for group,refq in [(434,1802014),(451,1801737),(470,1801838)]:
        log=(base/f"runs/g{group}_first_q_{refq}/rank_0.log").read_text()
        times=re.findall(r"Time elapsed since last coarse step:\s*([\d.]+) s",log)
        assert len(times)==1
        sec=float(times[0])
        result["first_step_runtime_scenarios"].append(dict(group=group,seconds=sec,
            hours_for_160_at_first_step_rate=160*sec/3600,
            limit_seconds_per_update_before_overhead=46*3600/160))
    return result


if __name__=="__main__":
    print(json.dumps(verify(Path(sys.argv[1])),indent=2,allow_nan=False))
