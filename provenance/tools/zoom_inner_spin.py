"""Separate the effects of the two velocity fields and gas weights at z=99."""
import csv
import gzip
import json
from pathlib import Path

import numpy as np

from lcdm_g434_trace_density import grid, traced


def angle(a, b):
    assert min(np.linalg.norm(a), np.linalg.norm(b)) > 0
    return np.degrees(np.arctan2(np.linalg.norm(np.cross(a, b)), np.dot(a, b)))


def selections(group, ids):
    with open("membership.csv") as f:
        catalog = csv.DictReader(f)
        names = catalog.fieldnames[2:]
        rows = [row for row in catalog if int(row["group"]) == group]
    assert len(names) == 5
    parent = np.array([int(row["parent_id"]) for row in rows])
    assert len(np.unique(parent)) == len(parent)
    idx = np.searchsorted(ids, parent)
    np.testing.assert_array_equal(ids[idx], parent)
    flags = np.zeros((len(ids), 5), dtype=bool)
    flags[idx] = np.array([[int(row[key]) for key in names] for row in rows])
    masks = dict(zip(names, flags.T, strict=True))
    masks.update(intersection=flags.all(axis=1), union=flags.any(axis=1))
    with open("history.csv") as f:
        numbers = {row["selection"]: int(row["n"]) for row in csv.DictReader(f)
                   if int(row["group"]) == group and int(row["z"]) == 0}
    assert {key: int(m.sum()) for key, m in masks.items()} == numbers
    return dict(full=np.ones(len(ids), dtype=bool), **masks)


def moments(seed, cells, rows):
    # Each row stores mass, two first moments, angular momentum and two squared norms.
    inputs = {}
    for m, omega in (("l", .315), ("q", .0493017)):
        path = seed / m / "ics/level_012"
        mask, offset = grid(path / "ic_refmap", 99, omega_m=omega)
        fields = []
        for field in ("ic_deltab", "ic_velbx", "ic_velby", "ic_velbz"):
            values, origin = grid(path / field, 99, omega_m=omega)
            np.testing.assert_array_equal(origin, offset)
            fields.append(values)
        inputs[m] = mask, offset, fields
    np.testing.assert_array_equal(inputs["l"][1], inputs["q"][1])
    assert np.all(np.ptp(cells, axis=0) < 128)
    dx = 25000 / (.6736*100*4096)
    # Adjacent array elements are adjacent in x in these Fortran records.
    child = np.indices((16,)*3).reshape(3, -1)[::-1].T + .5
    sums = {key: np.empty((len(cells), 12)) for key in ("ll", "lq", "ql", "qq")}
    centre = cells.mean(axis=0)+.5
    for i in range(0, len(cells), 24):
        sl = slice(i, i+24)
        r = ((cells[sl, None, :]-centre)*16 + child)*dx
        rho, vel = {}, {}
        for m, (mask, offset, fields) in inputs.items():
            delta, *v = [traced(mask, a, offset, cells[sl]) for a in fields]
            rho[m] = 1+delta
            assert rho[m].min() > .1
            vel[m] = np.stack(v, axis=-1)
        for (w, v), table in sums.items():
            y = table[sl]
            y[:, 0] = rho[w].sum(axis=1)
            for j, value in [(1, r), (4, vel[v]), (7, np.cross(r, vel[v]))]:
                y[:, j:j+3] = np.einsum("ij,ijk->ik", rho[w], value)
            for j, value in [(10, r), (11, vel[v])]:
                y[:, j] = np.einsum("ij,ijk,ijk->i", rho[w], value, value)
    for m, tag in (("l","lcdm"), ("q","qumond")):
        ref = [float(row[tag+"_mass_over_box_baryons"]) for row in rows]
        for v in "lq":
            np.testing.assert_allclose(sums[m+v][:, 0]/8**12, ref, rtol=1e-12, atol=0)
    return sums


def properties(table):
    s = table.sum(axis=0)
    s /= s[0]
    r, v = s[1:4], s[4:7]
    j = s[7:10]-np.cross(r,v)
    size = np.sqrt(s[10]-r@r)
    speed = np.sqrt(s[11]-v@v)
    value = np.linalg.norm(j)
    coherence = value/(size*speed)
    assert 0 < coherence <= 1+1e-12
    return j, value, size, speed, coherence


def analyse(target, old):
    with gzip.open(target+".csv.gz","rt") as f:
        rows = list(csv.DictReader(f))
    ids = np.array([int(row["parent_dm_id"]) for row in rows])
    assert (np.diff(ids)>0).all()
    masks = selections(int(target[1:]), ids)
    info = json.loads(Path(target+".json").read_text())
    cells = np.array([[int(row["zoom_i"+a]) for a in "xyz"] for row in rows])
    assert len(cells) == info["r3_cells"] == len(np.unique(cells, axis=0))
    raw = np.array([[int(row["i"+a]) for a in "xyz"] for row in rows])
    np.testing.assert_array_equal((raw+info["shift_xyz"])%256, cells)
    tables = moments(Path(info["seed"]), cells, rows)
    results = []
    for name, mask in masks.items():
        stats = {key: properties(t[mask]) for key,t in tables.items()}
        l, q = stats["ll"], stats["qq"]
        if name == "full":
            for key, branch in [("lcdm",l), ("qumond",q)]:
                np.testing.assert_allclose(branch[0], old[target]["12"][key]["j_xyz_kpc_kms"],
                                           rtol=1e-10, atol=1e-12)
        row = dict(target=target, selection=name, parents=int(mask.sum()), ratio=q[1]/l[1],
                   angle_deg=angle(l[0], q[0]), size_ratio=q[2]/l[2],
                   velocity_rms_ratio=q[3]/l[3], coherence_ratio=q[4]/l[4])
        np.testing.assert_allclose(row["ratio"], np.prod([q[i]/l[i] for i in (2,3,4)]), rtol=1e-12)
        # The first letter fixes density weights, the second fixes velocities.
        for k, (j, mag, size, speed, factor) in stats.items():
            row.update({k+"_"+col: value for col,value in zip(
                ("jx","jy","jz","j","r_rms","v_rms","coherence"),
                [*j,mag,size,speed,factor], strict=True)})
        for m in "lq":
            same_vel = stats["l"+m],stats["q"+m]
            same_mass = stats[m+"l"],stats[m+"q"]
            for key, (a,b) in (("fixed_vel_",same_vel), ("fixed_mass_",same_mass)):
                row[key+m+"_angle_deg"] = angle(a[0],b[0])
                row[key+m+"_ratio"] = b[1]/a[1]
        results.append(row)
    return results


if __name__=="__main__":
    old = json.loads(Path("spin.json").read_text())
    rows = [row for name in ("g434","g451","g470") for row in analyse(name, old)]
    with open("inner.csv","x",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=rows[0].keys(),lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    for key in ("ratio","angle_deg","velocity_rms_ratio","coherence_ratio","fixed_vel_l_angle_deg",
                "fixed_vel_q_angle_deg","fixed_mass_l_angle_deg","fixed_mass_q_angle_deg",
                "fixed_vel_l_ratio","fixed_vel_q_ratio","fixed_mass_l_ratio","fixed_mass_q_ratio"):
        for name in ("g434","g451","g470"):
            selected=[row[key] for row in rows if row["target"]==name]
            assert len(selected)==8 and np.isfinite(selected).all()
            print(name, key, "full, five-centre min/max, intersection, union",
                  *(format(v,".6g") for v in [selected[0],min(selected[1:6]),max(selected[1:6]),*selected[6:]]))
