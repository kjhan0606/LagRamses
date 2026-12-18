"""Reconstruct the actual finite-volume update and same-state trial updates."""
from pathlib import Path
import json
import math
import sys

def thermal(u):
    assert u[0] > 0
    return u[4] - 0.5 * sum(x*x for x in u[1:4]) / u[0]

def observe(steps):
    trials, actual = {}, {}
    for line in Path("rank_12.log").read_text().splitlines():
        tokens = line.split()
        if not tokens or not tokens[0].startswith("RAR_QUMOND_FLUX"):
            continue
        step = int(tokens[1])
        if tokens[0] == "RAR_QUMOND_FLUX_ACTUAL_V1":
            assert step not in actual and len(tokens)==7
            actual[step] = list(map(float,tokens[2:]))
            continue
        assert tokens[0]=="RAR_QUMOND_FLUX_V1" and len(tokens)==25
        key = tuple(map(int,tokens[1:4]))
        assert key not in trials
        trials[key] = list(map(float,tokens[4:]))
        assert all(map(math.isfinite,trials[key]))
    assert set(actual)==set(steps) and len(trials)==25*len(steps)
    results = []
    for step in steps:
        initial = trials[step,1,0][1:6]
        assert thermal(initial)>0
        row = dict(step=step, initial=thermal(initial), actual=thermal(actual[step]))
        for m,label in enumerate(("hllc2","hllc1","hllc0","llf0","hllc2_no_predictor_force"),1):
            row[label] = []
            for j in range(5):
                values = trials[step,m,j]
                assert values[1:6]==initial and values[0]==trials[step,1,0][0]/2**j
                u = initial.copy()
                for d in range(3):
                    u = [u[i]+values[6+5*d+i] for i in range(5)]
                if m==1 and j==0:
                    assert all(math.isclose(x,y,rel_tol=2e-14) for x,y in zip(u,actual[step])), (step,u,actual[step])
                row[label].append(thermal(u))
        results.append(row)
    return results

if __name__=="__main__":
    steps = {"gate":[0,1],"replay":[0,1,*range(300,311)]}[sys.argv[1]]
    print(json.dumps(observe(steps),indent=2,allow_nan=False))
