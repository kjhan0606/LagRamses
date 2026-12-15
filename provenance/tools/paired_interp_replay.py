"""Measure entropy losses and changes in gas growth on all three fixed hierarchies."""
import csv
import json
from pathlib import Path
import numpy as np
from paired_entropy import volumes, measure, localize
from paired_interp_compare import energy, witness, growth


def main():
    ref = json.loads(Path("audit.json").read_text())
    initial = np.load("endpoints.npz")
    rows = []
    previous = {}
    for n in (16, 32, 64):
        for mode in (0, 1):
            code = "unit1" if n == 64 else f"unit{n}"
            if mode == 0:
                data = np.load(f"{n}_unit.npz")
                final = initial[f"unit{n}"]
                record = ref[f"{n}_unit"]
            else:
                data = np.load(code+".npz")
                final = data["final"]
                record = json.loads(Path(code+".json").read_text())
            assert record["steps"] == 60
            np.testing.assert_equal(record["a_end"], ref["64_unit"]["a_end"])
            start = initial[f"start{n}"]
            a, b = [np.column_stack((arr, volumes(n))) for arr in (start, final)]
            thermal = measure(a, b)
            loc = localize(a, b, n)
            w = witness(start, final, n)
            u, c, tr = energy(data["phase"], data["endpoint"])
            np.testing.assert_allclose([thermal["mass_below"], loc["base_edge_below"],
                                      thermal["minimum_K_ratio"], thermal["dlogK"],
                                      thermal["U_over_U0"], record["final_U_over_U0"]],
                                     [w["mass"], w["edge"], w["minimum"], w["dlogK"], u, u],
                                     atol=4.e-12, rtol=0.)
            assert w["n"] == thermal["n_below"]
            np.testing.assert_allclose(record["delta_mass_weighted_lnK"], w["dlogK"], atol=2e-13, rtol=0.)
            if mode:
                for k, v in {**thermal, **loc}.items():
                    np.testing.assert_allclose(record["thermal"][k], v, atol=1e-13, rtol=2e-12)
            g = data["gas"][[0, -2, -1]]
            vector = growth(g)
            norm = np.linalg.norm
            if mode == 0:
                baseline, first = vector, g.copy()
            else:
                np.testing.assert_array_equal(g[0], first[0])
                np.testing.assert_array_equal(g[:, :4], first[:, :4])
            change = norm(vector-baseline)/norm(baseline)
            if mode:
                np.testing.assert_allclose(change, record["reference_growth_distance"], atol=2.e-12, rtol=0.)
            distance = norm(vector-previous[mode])/norm(vector) if n>16 else None
            previous[mode] = vector
            row = dict(N=n, mode=mode, z=1./record["a_end"]-1., fraction_U=u,
                       correction=c, dlogK=w["dlogK"], cap_loss=thermal["deficit"],
                       min_K_ratio=w["minimum"], bad_cell_count=w["n"], face_count=w["n_face"],
                       bad_mass=w["mass"], face_mass=w["face"], edge_mass=loc["base_edge_mass"],
                       edge_min=loc["base_edge_min"], max_mass_drift=record["max_abs_mass_drift"],
                       delta_at_z47=change, adjacent_mesh_z47=distance)
            rows.append(row)
            print(n, mode, " ".join(f"{k}={row[k]:.7g}" for k in
                ("min_K_ratio", "bad_cell_count", "face_count", "bad_mass", "dlogK", "delta_at_z47")))
    with open("mesh.csv", "x", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print("Checked both energy interpolation choices on the three meshes.")


if __name__ == "__main__":
    main()
