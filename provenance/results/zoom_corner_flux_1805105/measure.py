"""Compare the energy budgets of all eight corners in the dense QUMOND fixture."""
import csv
import itertools
import sys

import numpy as np


def energy(state):
    density, *momentum, total = state
    assert density > 0
    return total - np.dot(momentum, momentum)/(2*density)


def budgets(face_path, mesh_path, kick_path):
    mesh = np.loadtxt(mesh_path)
    leaves = mesh[mesh[:, 1] == 6]
    coords = {int(c[0]): tuple(np.floor(64*c[2:5]).astype(int)) for c in leaves}
    lower = np.min(list(coords.values()), axis=0)
    upper = np.max(list(coords.values()), axis=0)
    assert set(coords.values()) == set(itertools.product(*(range(a,b+1) for a,b in zip(lower,upper))))
    faces = np.loadtxt(face_path)
    kicks = np.loadtxt(kick_path)
    kicks = kicks[(kicks[:,0]==0) & (kicks[:,2]==6)]
    assert len(set(kicks[:,1])) == len(kicks) == len(coords) == 64
    kick_by_id = {int(row[1]):row for row in kicks}
    assert set(faces[:,0]) == set(kick_by_id) == set(coords)
    for cell, pos in sorted(coords.items()):
        if not all(p in (a,b) for p,a,b in zip(pos,lower,upper)):
            continue
        rows = faces[faces[:,0]==cell]
        rows = rows[np.argsort(rows[:,1])]
        np.testing.assert_array_equal(rows[:,1], [1,2,3])
        u = rows[0,7:12]
        v = u[1:4]/u[0]
        flux = rows[:,12:22].reshape(3,2,5).copy()
        flux[:,1] *= -1
        end = u + flux.sum(axis=(0,1))
        reference = kick_by_id[cell][[4,9,10,11,12]]
        np.testing.assert_allclose(end, reference, rtol=1.e-13, atol=1.e-16)
        linear = flux[:,:,4] - flux[:,:,1:4] @ v + 0.5*np.dot(v,v)*flux[:,:,0]
        outer = (np.array(pos)==upper).astype(int)
        outside = linear[np.arange(3),outer]
        inside = linear[np.arange(3),1-outer]
        recoil = -0.5*end[0]*np.sum((end[1:4]/end[0]-v)**2)
        initial = energy(u)
        final = energy(reference)
        np.testing.assert_allclose(initial+outside.sum()+inside.sum()+recoil, final, rtol=0, atol=1.e-16)
        yield dict(cell=cell,x=pos[0],y=pos[1],z=pos[2],initial=initial, final=final,
                   **dict(zip(["outer_x","outer_y","outer_z"],outside)),
                   **dict(zip(["inner_x","inner_y","inner_z"],inside)), recoil=recoil)


if __name__ == "__main__":
    results = list(budgets(*sys.argv[1:]))
    assert len(results)==8 and sum(r["final"] < 0 for r in results)==4
    writer = csv.DictWriter(sys.stdout, fieldnames=list(results[0]))
    writer.writeheader()
    writer.writerows(results)
