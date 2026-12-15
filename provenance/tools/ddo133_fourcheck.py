"""Match configurations before varying beam, mesh and box length."""
import sys
import csv
from pathlib import Path
from itertools import product
from collections import defaultdict
from ddo133_maps import write_csv


def run(path,out):
    groups=defaultdict(dict)
    keys=("task","light","gas","pattern","drag","halo","ds","dc")
    with path.open() as f:
        for row in csv.DictReader(f):
            g=groups[tuple(row[k] for k in keys)]
            a=row["mesh"],row["beam"]
            assert a not in g
            g[a]=row
    assert len(groups)==5184
    rows=[]
    for key,g in groups.items():
        assert set(g)==set(product(("base","fine","wide"),("robust","natural")))
        if not all(int(r["weak"]) for r in g.values()):
            continue
        def floor(metric):
            return min(float(r[metric]) for r in g.values())
        rows.append(dict(zip(keys,key),**{k:floor(k) for k in ("original","mixed","joint","free5")}))
    summary=[]
    for halo in ("nfw","dc14"):
        for speed,drag in product(("0.0","5.0","10.0"),("0.2","0.5")):
            sub=[r for r in rows if (r["halo"],r["pattern"],r["drag"])==(halo,speed,drag)]
            high=[r for r in sub if r["free5"]>=1]
            summary.append(dict(halo=halo,pattern=speed,drag=drag,weak=len(sub),
                                joint=sum(r["joint"]>=1 for r in sub),free5=len(high),
                                tasks=" ".join(sorted(set(r["task"] for r in high))),
                                sources=len(set((r["task"],r["light"],r["gas"]) for r in high)),
                                best=max((r["free5"] for r in sub),default=None)))
        assert sum(r["weak"] for r in summary if r["halo"]==halo)==sum(r["halo"]==halo for r in rows)
    out.mkdir()
    write_csv(out/"minima.csv",rows)
    write_csv(out/"summary.csv",summary)


if __name__=="__main__":
    run(*map(Path,sys.argv[1:]))
