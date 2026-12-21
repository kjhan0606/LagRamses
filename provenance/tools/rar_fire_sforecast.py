"""Choose the halo by the gas curves alone, then predict both populations."""
import csv
from statistics import median


def read(name):
    with open(name+".csv") as f:
        return list(csv.DictReader(f))


def write(name,rows):
    with open(name+".csv","x",newline="") as f:
        out = csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator="\n")
        out.writeheader()
        out.writerows(rows)


trials = read("trials")
obs = read("checks")
results = []
for w in read("best"):
    def same(t):
        return all(t[k]==w[k] for k in ("host","beam","n","angle","split"))

    fits = [t for t in trials if same(t) and t["mode"]==w["mode"]]
    assert len(fits)==7
    first,runner = sorted(fits,key=lambda t:float(t["gas_only"]))[:2]
    assert float(runner["gas_only"])-float(first["gas_only"])>2.e-6
    p = sorted([t for t in obs if same(t)],key=lambda t:t["side"])
    assert [u["side"] for u in p]==["0","1"]
    def mismatch(x,y):
        return max(abs(float(u[x])-float(u[y])) for u in p)
    assert all(u["corrected"] for u in p)
    assert float(w["joint"])<=max(float(first["gas_only"]),float(first["gasfit_star"]))+2.e-6
    results.append(dict(**{k:w[k] for k in ("host","beam","n","angle","split","mode")},
                        donor=first["donor"],scale=float(first["gas_scale"]),
                        gas=float(first["gas_only"]),forecast=float(first["gasfit_star"]),joint=float(w["joint"]),
                        native_error=mismatch("kinetic","native"),transport=mismatch("kinetic","corrected"),
                        after_transport=mismatch("corrected","native"),
                        half0=float(p[0]["rhalf"]),half1=float(p[1]["rhalf"])))
assert len(results)==486
write("predictions",results)
summary = []
for host,beam in (("m11b","1"),("m11b","2"),("m11c","2"),("m11h","2")):
    for split in ("metal","birth","sky"):
        for mode in ("qumond","circular","gas"):
            sel = [t for t in results if (t["host"],t["beam"],t["split"],t["mode"])==(host,beam,split,mode)]
            fine = {t["angle"]:t for t in sel if t["n"]=="512"}
            assert len(fine)==(8 if host=="m11b" else 1)
            keys = ("gas","forecast","joint","native_error","transport","after_transport","half0","half1")
            summary.append(dict(host=host,beam=beam,split=split,mode=mode,
                                **{k:median(t[k] for t in fine.values()) for k in keys},
                                changed=sum(t["donor"]!=fine[t["angle"]]["donor"] for t in sel),
                                grid=max(abs(t["forecast"]-fine[t["angle"]]["forecast"]) for t in sel)))
write("summary",summary)
print("SPLIT_FORECAST_VERIFIED")
