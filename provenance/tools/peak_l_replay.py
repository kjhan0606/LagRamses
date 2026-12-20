"""Check native eight-rank returns against a virtual-cell replay and the reference."""
import json
import sys
from collections import Counter
from pathlib import Path
import numpy as np
from peak_l_p3_audit import records, stellar


def logs(root):
    return [(root/f"rank_{i}.log").read_text() for i in range(8)]


def summarize(texts, original):
    audit = stellar(texts)
    send, owner, counts = {}, {}, {}
    pairs = Counter()
    committed = []
    for rank, (text, ref) in enumerate(zip(texts, original), 1):
        for tag, width in (("RAR_POPIII_V1", 12), ("RAR_STELLAR_COMMIT_V1", 28),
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
            assert len(r) == 27
            step, tick, lev, dest, src, x, y, z, child = map(int, r[:9])
            assert 1 <= child <= 8 and 1 <= dest <= 8
            assert all(0 <= a < 2**lev and a%2 for a in (x,y,z))
            k = (step, tick, lev, dest, x, y, z, child)
            row = np.frombuffer(bytes.fromhex("".join(r[9:])), dtype=">f8")
            assert row.shape == (18,) and np.isfinite(row).all() and np.any(row)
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
    assert all(sum(kk[:3] == k for kk in counts) == 8 for k in {kk[:3] for kk in counts})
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
    print(json.dumps(summarize(logs(Path("trial")), logs(Path(sys.argv[1]))),
                     indent=2, allow_nan=False))
