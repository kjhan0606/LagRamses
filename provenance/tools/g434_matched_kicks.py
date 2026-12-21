"""Compare the acceleration used by the hydro kick in matched G434 leaves."""
import csv
import json
from pathlib import Path

import numpy as np

from g434_qwork import parse


def read(root):
    sampled = {}
    roster = set()
    for rank in range(16):
        for line in (root / f"rank_{rank}.log").read_text().splitlines():
            if not line.startswith("G434_QWORK_V1 "):
                continue
            row = parse(line)
            s, l = row["step"], row["level"]
            assert 276 <= s <= 283 and 8 <= l <= 13 and rank+1 == row["rank"]
            assert (s,l,rank) not in roster and row["leaves"] > 0
            roster.add((s,l,rank))
            xyz = np.asarray(row["xyz"])
            index = np.floor(xyz * 2**l).astype(int)
            np.testing.assert_array_equal((index+.5)/2**l, xyz)
            key = (s,l,*map(int,index))
            assert key not in sampled and row["dt"] > 0 and not any(row["bad"])
            sampled[key] = (2*np.asarray(row["half_dt_force"])/row["dt"], row["dt"],rank)
    return sampled,roster


def summarize(ref, delta):
    norm = np.linalg.norm(ref, axis=1)
    change = np.linalg.norm(delta, axis=1)
    assert np.all(norm>0)
    relative = change/norm
    return dict(samples=len(ref),max_relative=float(max(relative)),
                median_relative=float(np.median(relative)),
                p95_relative=float(np.quantile(relative,.95)),
                rms_difference_over_rms_reference=float(np.linalg.norm(delta)/np.linalg.norm(ref)))


def main():
    cold, a = read(Path("cold"))
    warm, b = read(Path("warm"))
    assert a == b and {key[0] for key in a} == set(range(276,284))
    keys = sorted(cold.keys() & warm.keys())
    rows, refs, changes = [],[],[]
    for s,l,x,y,z in keys:
        left, dt, rank = cold[s,l,x,y,z]
        right, dt2, rank2 = warm[s,l,x,y,z]
        assert dt == dt2
        delta = right-left
        assert np.linalg.norm(left)>0
        rows.append(dict(step=s,level=l,ix=x,iy=y,iz=z,rank_cold=rank,rank_warm=rank2,dt=dt,
                         **dict(zip(("fx","fy","fz"),left)),**dict(zip(("dfx","dfy","dfz"),delta)),
                         relative_vector_difference=np.linalg.norm(delta)/np.linalg.norm(left)))
        refs.append(left)
        changes.append(delta)
    ref,delta = np.asarray(refs),np.asarray(changes)
    st = np.array([k[0] for k in keys])
    assert set(st) == set(range(276,284))
    # Both solves at restart precede the first remap. Measure their numerical baseline.
    for name in ("cold", "warm"):
        lines = (Path(name)/"rank_0.log").read_text().splitlines()
        first, = [i for i,line in enumerate(lines) if line.split()[:2] ==
                  ["RAR_QUMOND_MPI_REGRID_V1", "276"]]
        kicks = [i for i,line in enumerate(lines) if line.startswith("G434_QWORK_V1 276 ")]
        assert kicks and max(kicks) < first
    summaries = []
    for s in range(276,284):
        selected = st==s
        summaries.append(dict(step=s,cold_count=sum(k[0]==s for k in cold),
                              warm_count=sum(k[0]==s for k in warm),**summarize(ref[selected],delta[selected])))
    with open("matched.csv","x",newline="") as stream:
        writer = csv.DictWriter(stream,rows[0],lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    return dict(common=len(keys),only_cold=len(cold)-len(keys),only_warm=len(warm)-len(keys),
                post_first_remesh=summarize(ref[st>276],delta[st>276]),steps=summaries)


if __name__=="__main__":
    print(json.dumps(main(),indent=2,allow_nan=False))
