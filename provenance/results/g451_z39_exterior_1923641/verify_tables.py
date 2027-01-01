"""Validate the compact G451 tables without opening a snapshot or solving for forces."""

import csv
import json
from math import isclose, isfinite
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
SIZES = ("256", "512")
SITES = ("tag", "full")
RADII = [1, 2, 4, 8, 12, 16]


def check(condition, *details):
    if not condition:
        raise ValueError(details)


def same(a, b):
    check(isclose(a, b, abs_tol=1.e-26, rel_tol=1.e-10), a, b)


def load_tables():
    old = json.loads((HERE / "z49_parent_rings.json").read_text())
    new = json.loads((HERE / "evolution.json").read_text())
    check(old["step"] == 621 and old["active_stars"] == 0 and old["azimuths"] == 64, "earlier output")
    check(new["step"] == 779 and new["redshift"] == 39, "later output")
    same(old["redshift"], new["reference_redshift"])
    check(new["proper_radii_kpc"] == RADII, "radii")
    for table in old, new:
        small, large = (table["meshes"][size] for size in SIZES)
        same(small["cell_proper_kpc"], 2*large["cell_proper_kpc"])
        for site in SITES:
            for key in "centre_box", "cutout_width_proper_kpc", "cutout_gas_mass_msun":
                a, b = (m["sites"][site][key] for m in (small, large))
                if key == "centre_box":
                    check(a == b, key, site)
                else:
                    same(a, b)
            for mesh in (small, large):
                s = mesh["sites"][site]
                same(s["cutout_width_proper_kpc"], mesh["cells"]*mesh["cell_proper_kpc"]/16)
                check(s["newtonian_linearity_max_m_s2"] < 1.e-22, "Newtonian linearity")
                check(s["uniform_remainder_source_closure_m_s2"] < 1.e-22, "source partition")
                for key in ("exterior_residual", "interior_residual", "interior_uniform_exterior_residual",
                            "uniform_remainder_source_poisson_residual"):
                    for residual in (*s[key].values(), *mesh["full_residual"].values()):
                        check(0 <= residual < 1.e-9, "Poisson residual", residual)
                check([r["radius_proper_kpc"] for r in s["rings"]] == RADII, "grid radii")
                for i, row in enumerate(s["rings"]):
                    same(row["native_qumond_m_s2"], small["sites"][site]["rings"][i]["native_qumond_m_s2"])
                    check(row["parent_resolved"] == (RADII[i] >= 2*mesh["cell_proper_kpc"]), "spacing")
                    norm = row["nonadditive_rms_m_s2"]
                    error = row["nonadditive_minus_uniform_rms_m_s2"]
                    check(norm > 0 and error >= 0, "RMS amplitudes")
                    same(error/norm, row["nonadditive_minus_uniform_relative_rms"])
                    parts = row["uniform_remainder_source_rms_m_s2"]
                    a, b = parts["inside"], parts["outside"]
                    check(abs(a-b)-1.e-24 <= error <= a+b+1.e-24, "RMS triangle inequality")
    return old["meshes"], new["meshes"]


def paired_rows():
    before, after = load_tables()
    for site in SITES:
        for i, radius in enumerate(RADII):
            rows = []
            for n in SIZES:
                a = before[n]["sites"][site]["rings"][i]
                b = after[n]["sites"][site]["rings"][i]
                frozen = after[n]["unsplit_sites"]["old_"+site][i]
                same(frozen["native_qumond_m_s2"],
                     after["256"]["unsplit_sites"]["old_"+site][i]["native_qumond_m_s2"])
                delta = after[n]["epoch_comparison"][site]["rings"][i]
                check(radius == frozen["radius_proper_kpc"] == delta["radius_proper_kpc"], "paired radii")
                for name, row in (("earlier", a), ("later", b)):
                    for k, v in delta[name+"_medians_m_s2"].items():
                        same(v, row["inward_median_m_s2"][k])
                g0, g1 = (row["inward_median_m_s2"]["full_qumond"] for row in (a, b))
                gf = frozen["full_qumond_m_s2"]
                same(gf-g0, delta["evolution_in_old_frame_m_s2"])
                same(g1-gf, delta["frame_change_at_z39_m_s2"])
                same(g1-g0, delta["evolution_in_old_frame_m_s2"]+delta["frame_change_at_z39_m_s2"])
                resolved = a["parent_resolved"] and b["parent_resolved"] and frozen["parent_resolved"]
                native = a["native_amr_resolved"] and b["native_amr_resolved"]
                check(delta["parent_resolved_at_both"] == resolved and
                      delta["native_resolved_at_both"] == native, "resolution flags")
                if resolved and native:
                    vals = dict(site=site, radius_kpc=radius, cells_per_side=int(n),
                                g49=g0, g39_at_old_frame=gf, g39=g1,
                                native49=a["native_qumond_m_s2"], native39=b["native_qumond_m_s2"],
                                native39_at_old_frame=frozen["native_qumond_m_s2"],
                                change_fixed=gf-g0, change_frame=g1-gf)
                    for label, row in (("49", a), ("39", b)):
                        vals["residual_pct"+label] = 100*row["nonadditive_minus_uniform_relative_rms"]
                        vals["nonadditive"+label] = row["nonadditive_rms_m_s2"]
                        vals["residual"+label] = row["nonadditive_minus_uniform_rms_m_s2"]
                        for part in "inside", "outside":
                            vals[part+label] = row["uniform_remainder_source_rms_m_s2"][part]
                    check(all(isfinite(v) for k, v in vals.items() if k != "site"), "nonfinite values")
                    rows.append(vals)
            if len(rows) == len(SIZES):
                yield from rows


if __name__ == "__main__":
    records = list(paired_rows())
    check(len(records) == 12 and {r["radius_kpc"] for r in records} == {8, 12, 16}, "common sample")
    writer = csv.DictWriter(sys.stdout, fieldnames=records[0], lineterminator="\n")
    writer.writeheader()
    writer.writerows(records)
