"""Check compiled residuals, matched contrasts and apparent accelerations in the same annuli."""
import csv

import numpy as np


def read(filename):
    with open(filename+".csv") as f:
        return list(csv.DictReader(f))


def write(name,rows):
    with open(name+".csv","x",newline="") as f:
        w = csv.DictWriter(f,list(rows[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def validate(level):
    text = open(f"progress{level}.txt").read().split()
    solve, balance = [], []
    for j,t in enumerate(text):
        if t == "SOLVE":
            leaves, m, k, count = map(int,text[j+1:j+5])
            residual, err = float(text[j+5]), int(text[j+6])
            assert err == 0 and 0 <= residual <= 1.e-9 and 0 < count <= 1200
            solve.append((m,k))
        if t == "BALANCE":
            balance.append(float(text[j+1]))
    assert solve == [(1,1),(1,2),(2,1),(2,2)]
    assert len(balance)==2 and max(balance)<=1.e-12
    return leaves


summary, contrasts, residuals = [], [], []
pairs = [(7.75,9.75),(7.75,10.25),(8.25,10.25)]
fine = read("curves")
for level in (8,9):
    n = validate(level)
    rows = read(f"measure{level}")
    assert all(int(t["leaves"]) == n for t in rows)
    for j,mode in enumerate(("sphere","disc")):
        data = {float(t["radius"]):t for t in rows if t["mode"]==mode}
        assert sorted(data) == list(np.arange(7.5,10.501,.125))
        chosen = [t for t in fine if float(t["fraction"]) == j and float(t["radius"]) in data]
        assert len(chosen)==len(data)
        for t in chosen:
            r = float(t["radius"])
            for k in ("bar","Q"):
                np.testing.assert_allclose(float(t[k]),float(data[r][k+"_ref"]),rtol=1.e-10,atol=0)
        for k in ("bar","Q"):
            err = np.array([float(t[k+"_error"]) for t in data.values()])
            summary.append(dict(level=level,mode=mode,field=k,max_fractional_error=max(abs(err)),
                                rms_fractional_error=np.sqrt(np.mean(err**2))))
        for a,b in pairs:
            def d(k):
                return np.log10(float(data[b][k])/float(data[a][k]))
            x,y = [float(data[r]["bar"]) for r in (a,b)]
            scalar = np.log10(y*(.5+np.sqrt(.25+1.2e-10/y))/(x*(.5+np.sqrt(.25+1.2e-10/x))))
            record = dict(level=level,mode=mode,a=a,b=b,bar=d("bar"),Q=d("Q"),
                          scalar=scalar,excess=d("Q")-scalar,reference_bar=d("bar_ref"),
                          reference_Q=d("Q_ref"),drift_Q=d("Q")-d("Q_ref"))
            contrasts.append(record)
            print(*record.values())
    by_key = {(t["mode"],float(t["radius"])):t for t in rows}
    for r in sorted(set(a for p in pairs for a in p)):
        def ratio(k):
            return float(by_key["disc",r][k])/float(by_key["sphere",r][k])-1
        residuals.append(dict(level=level,radius=r,bar_difference=ratio("bar"),Q_difference=ratio("Q")))
write("stats",summary)
write("contrast",contrasts)
write("matching",residuals)
print("FIRE_COMPOSITE_CHECKED")
