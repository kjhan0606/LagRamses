"""Check native MPI returns against a virtual-cell replay and the reference."""
import json
import sys
from collections import Counter
from pathlib import Path
import numpy as np
from peak_l_p3_audit import records, stellar


def logs(root,n):
    return [(root/f"rank_{i}.log").read_text() for i in range(n)]


def summarize(texts, original,nvar):
    if nvar == 19:
        assert len(texts)==4
        tags = ("RAR_RETURN_ROW_V1", "RAR_MPI_SSP_ID_V1", "RAR_POPIII_ID_V1")
        for text, ref in zip(texts, original):
            for tag in tags:
                actual, previous = [[l.split() for l in t.splitlines() if l.startswith(tag)] for t in (text,ref)]
                assert actual == previous
        rows = [line for t in texts for line in t.splitlines() if line.startswith(tags[0])]
        ids = [line.split() for t in texts for line in t.splitlines() if line.startswith(tags[1])]
        assert rows and ids and all(v[1]==v[7] for v in ids)
        assert len({(v[5],v[6]) for v in ids}) == len(ids)
        audit = dict(commits=len(ids), positive_rows=len(rows), original_job=1791797)
    else:
        assert len(texts)==8 and nvar==18
        audit = stellar(texts)
    send, owner, counts = {}, {}, {}
    pairs = Counter()
    committed = []
    for rank, (text, ref) in enumerate(zip(texts, original), 1):
        for tag, width in (("RAR_POPIII_V1", 12), ("RAR_STELLAR_COMMIT_V1", 10+nvar),
                           ("RAR_STELLAR_ELEMENT_V1", 9), ("RAR_STELLAR_BIRTH_V1", 13)):
            rows = records(text, tag, width)
            np.testing.assert_array_equal(rows, records(ref, tag, width))
            if tag == "RAR_STELLAR_COMMIT_V1":
                committed.extend(rows[:, 10:])
        for line in text.splitlines():
            if "RAR_REPLAY_" not in line:
                continue
            tag, *r = line.split()
            if tag == "RAR_REPLAY_COUNT":
                task, step, tick, lev, cells, nonzero, remote = map(int, r)
                k = (step, tick, lev, task)
                assert task == rank and k not in counts and 0 <= remote <= nonzero <= cells
                counts[k] = (cells, nonzero, remote)
                continue
            assert len(r) == 9+nvar
            step, tick, lev, dest, src, x, y, z, child = map(int, r[:9])
            assert 1 <= child <= 8 and 1 <= dest <= len(texts)
            assert all(0 <= a < 2**lev and a%2 for a in (x,y,z))
            k = (step, tick, lev, dest, x, y, z, child)
            row = np.frombuffer(bytes.fromhex("".join(r[9:])), dtype=">f8")
            assert row.shape == (nvar,) and np.isfinite(row).all() and np.any(row)
            if tag == "RAR_REPLAY_SEND":
                assert src == rank and dest != rank and k not in send
                pairs[src,dest] += 1
                send[k] = row
            else:
                assert tag == "RAR_REPLAY_OWNER" and dest == rank and src == 0 and k not in owner
                owner[k] = row
    assert send and send.keys() <= owner.keys()
    for k, row in send.items():
        np.testing.assert_array_equal(row, owner[k])
    assert {k[:4] for k in owner} <= counts.keys()
    assert all(sum(kk[:3] == k for kk in counts) == len(texts) for k in {kk[:3] for kk in counts})
    for j, group in enumerate((owner,send),1):
        counter = Counter(k[:4] for k in group)
        assert all(counter[k] == v[j] for k,v in counts.items())
    def budget(group):
        return np.sum([v*2.**(-3*k[2]) for k,v in group.items()], axis=0)
    total = budget(owner)
    remote = budget(send)
    np.testing.assert_allclose(total, np.sum(committed,axis=0), rtol=1.e-10, atol=1.e-24)
    assert all(remote[j] > 0 for j in (0,4,5))
    return dict(owner_cell_visits=sum(c[0] for c in counts.values()), updated=len(owner),
                replayed=len(send), rank_pairs={f"{s}->{d}":n for (s,d),n in sorted(pairs.items())},
                levels=sorted({k[2] for k in send}), steps=sorted({k[0] for k in send}),
                total_code=total.tolist(), replay_code=remote.tolist(),
                fraction_mass=remote[0]/total[0], fraction_energy=remote[4]/total[4],
                fraction_metals=remote[5]/total[5], stellar=audit,
                scope="Forced replay of measured gas increments. No stellar migration inference.")


if __name__ == "__main__":
    assert sys.flags.optimize == 0
    n = 4 if len(sys.argv)>2 and sys.argv[2]=="q" else 8
    print(json.dumps(summarize(logs(Path("trial"),n), logs(Path(sys.argv[1]),n),19 if n==4 else 18),
                     indent=2, allow_nan=False))
