"""Matched cooling-clock test on a fixed composite mesh."""
import re
from pathlib import Path
import json
import sys
import numpy as np
from check_qumond_cosmo_step import read_epoch, H0, BOX_MPC


def durations(log, levels, times, dt, scales, h, reference):
    rows = [re.sub(r"= +","=",line).split() for line in log.splitlines() if "[RAR_FRW_CLOCK]" in line]
    levels = set(map(int, levels))
    if len(rows)!=len(times)*len(levels):
        raise ValueError("Missing thermal clocks")
    seconds = np.zeros(len(times))
    endpoints = dt*np.square(scales[1:])*3.08e24/(1.e5*h)
    lower = dt*np.square(scales[:-1])*3.08e24/(1.e5*h)
    seen = set()
    for row in rows:
        if len(row)!=6 or row[0]!="[RAR_FRW_CLOCK]":
            raise ValueError("Malformed thermal clock")
        fields = dict(pair.split("=") for pair in row[1:])
        level = int(fields["level"])
        i, = np.flatnonzero(np.abs(times-float(fields["end"]))<=2.e-13)
        if level not in levels or (i,level) in seen or dt[i]!=float(fields["dt"]):
            raise ValueError("Unmatched thermal clock")
        seen.add((i,level))
        value = float(fields["seconds"])
        np.testing.assert_allclose(float(fields["endpoint_seconds"]),endpoints[i],rtol=1e-13,atol=0.)
        if not lower[i]<value<endpoints[i] or seconds[i] not in (0.,value):
            raise ValueError("Inconsistent proper interval")
        seconds[i] = value
    exact = np.asarray(reference)*365.25*86400*1.e9
    np.testing.assert_allclose(seconds,exact,rtol=.002,atol=0.)
    return seconds,dict(integrated_seconds=seconds.tolist(),endpoint_seconds=endpoints.tolist(),
        max_relative_frw_error=float(max(abs(seconds/exact-1))),
        endpoint_excess_fraction=float(endpoints.sum()/seconds.sum()-1))


def contrast(old,new):
    results = {}
    for case in ("newtonian","qumond","qumond_zero"):
        ref,run = [json.loads((folder/case/"summary.json").read_text()) for folder in (old,new)]
        if ref["proper_clock"]!=run["proper_clock"] or ref["supercomoving_dt"]!=run["supercomoving_dt"]:
            raise ValueError("Stellar clocks changed")
        rms = []
        for i in range(2*run["steps"]+1):
            x,y = [read_epoch(folder/case/f"composite_epoch_{i:05d}_leaf.tsv") for folder in (old,new)]
            if x[:2]!=y[:2]:
                raise ValueError("Off epoch")
            np.testing.assert_array_equal(x[2],y[2])
            np.testing.assert_array_equal(x[3][:,:6],y[3][:,:6])
            if i==0:
                np.testing.assert_array_equal(x[3],y[3])
            a=x[0]
            unit = a*BOX_MPC*3.08e24/(a*a*3.08e24/(float(np.float32(H0))*1.e5))**2
            diff=(x[3][:,10:13]-y[3][:,10:13])*unit
            rms.append(float(np.sqrt((x[3][:,5]**3)@np.sum(diff**2,axis=1))))
        cooling = [s["source_energy"]["total_erg"]["cooling"] for s in (ref,run)]
        results[case]=dict(cooling_erg_endpoint_integral=cooling,
            relative_cooling_change=cooling[1]/cooling[0]-1,
            births_endpoint_integral=[s["births"] for s in (ref,run)],
            force_rms_difference_cm_s2=rms,**run["cooling"]["clock"])
    print(json.dumps(results,indent=2,allow_nan=False))


if __name__=="__main__":
    contrast(*map(Path,sys.argv[1:]))
