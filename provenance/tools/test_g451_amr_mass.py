"""Small manufactured AMR hierarchies. No simulation inputs or observational data."""
import json
import unittest

import h5py
import numpy as np

import g451_amr_mass as a
from g451_refine import test as check_cic


def add_oct(f, level, xyz, rho, refined=()):
    key = f"level_{level}"
    m = f.require_group("amr").create_group(key)
    for i, x in enumerate(xyz):
        m[f"xg_{i+1}"] = [(x+.5)/2**(level-1)]
    flags = np.zeros(8, dtype=int)
    flags[list(refined)] = 1
    m["son_flag"] = flags
    h = f.require_group("hydro").create_group(key)
    h["uold_1"] = rho
    h["uold_18"] = .75*rho
    h["uold_19"] = .25*rho


class Mesh(unittest.TestCase):
    def setUp(self):
        self.f = h5py.File("mesh.h5", "w", driver="core", backing_store=False)
        self.addCleanup(self.f.close)
        self.xyz = np.array([275, 180, 2047])
        self.pos = 2*self.xyz+[1, 0, 0]
        rho = np.ones(8)
        rho[1] = 10000.  # stale parent
        add_oct(self.f, 12, self.xyz, rho, [1])
        rho[1] = 1.
        rho[3] = 10000.  # stale at second split
        add_oct(self.f, 13, self.pos, rho, [3])
        add_oct(self.f, 14, 2*self.pos+[1, 1, 0], np.full(8, 9.))
        self.base = a.index_for(a.cell_keys(self.pos[None], a.SIDE))

    def test_nested_conservation_and_tracer(self):
        np.testing.assert_array_equal(a.parents(self.f), a.cell_keys(self.pos[None], a.SIDE))
        loc = a.cell_keys(self.pos[None]%16, 16)[0]
        for model in "lq":
            r = a.restrict(self.f, model, self.base, 1/a.SIDE**3, np.arange(8.))
            self.assertEqual(np.isfinite(r["gas"]).sum(), 8)
            self.assertEqual(np.nansum(r["gas"]), 9.)
            self.assertEqual(r["gas"][loc], 2.)
            self.assertTrue(r["split"][loc])
            self.assertEqual(r["dm"][loc], 1.)
            self.assertEqual(r["tagged"][loc], model == "l")

    def test_no_child(self):
        del self.f["amr/level_14"]
        with self.assertRaises(ValueError):
            a.restrict(self.f, "q", self.base, 1/a.SIDE**3)

    def test_child_moved(self):
        self.f["amr/level_13/xg_1"][0] += 1/a.SIDE
        with self.assertRaises(ValueError):
            a.parents(self.f)

    def test_cic(self):
        check_cic()


class Matched(unittest.TestCase):
    def test_weighted_control(self):
        n = 2*a.STRIDE
        rows = {k: dict(gas=np.ones(n), tagged=np.ones(n, bool), split=np.zeros(n, bool),
                        dm=np.zeros(n)) for k in a.EPOCHS}
        cut = a.STRIDE
        l, q = rows["l5"], rows["q5"]
        l["split"][[0, 4, 5, cut]] = True
        q["split"][[4, 6]] = True
        rows["l4"]["gas"][5] = np.nan
        l["gas"][:cut] = 3.
        l["gas"][cut:] = 7.
        l["gas"][[0, 4, 6, cut]] = [8., 3., 2., 7.]
        l["dm"][[4, 5, cut]] = [5., 0., 1.]
        l["tagged"][cut] = False
        report = a.summarize(rows, np.array([2, 2]))
        json.dumps(report, allow_nan=False)
        r = report["inner"]
        self.assertEqual((r["selected"], r["refined_both"], r["missing_any"]), (5, 1, 1))
        self.assertEqual(r["matched_with_control"]["cells"], 4)
        self.assertAlmostEqual(r["matched_with_control"]["fractional_mass_change"]["l"], 4.)
        self.assertAlmostEqual(r["unrefined_control"]["fractional_mass_change"]["l"], 3.)
        s = r["lcdm_refined_scores"]
        self.assertEqual((s["gas_sufficient"], s["needs_cdm"], s["below_even_with_cdm"]), (1, 1, 2))
        self.assertIsNone(report["outside"]["all_matched"])

    def test_no_support_for_control(self):
        rows = {k: dict(gas=np.ones(a.STRIDE), tagged=np.ones(a.STRIDE, bool),
                        split=np.ones(a.STRIDE, bool), dm=np.zeros(a.STRIDE)) for k in a.EPOCHS}
        r = a.summarize(rows, np.array([0]))["outside"]
        self.assertEqual(r["no_control"], a.STRIDE)
        self.assertIsNone(r["unrefined_control"])
        self.assertIsNone(r["matched_with_control"])
        self.assertEqual(r["all_matched"]["fractional_mass_change"]["q"], 0.)



class Pair(unittest.TestCase):
    def test_cross_epoch(self):
        from pathlib import Path
        import tempfile
        from unittest.mock import patch

        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            paths = {}
            for label in a.EPOCHS:
                l = label[0] == "l"
                now = label[1] == "5"
                writer = ("1913267" if l else "1910324") if now else ("1804836" if l else "1804835")
                run = root/f"g451_{'z39' if now else 'step621'}_{label[0]}_{writer}"
                snap = run/f"output_0000{label[1]}"
                snap.mkdir(parents=True)
                path = snap/f"data_0000{label[1]}.h5"
                paths[label] = path
                if now:
                    (run/"output_00004").symlink_to(paths[label[0]+"4"].parent)
                cfg = ("ivar_refine=18\nm_refine=100*8.0d0\nmass_cut_refine=2.45486929391821240e-11\n"
                       "var_cut_refine=0.5d0\n" if l else "ivar_refine=0\nm_refine=32768.,4096.,512.,64.,9*8.\n")
                (run/"effective.nml").write_text(cfg)
                ob, om = .0493017, .315 if l else .0493017
                aexp = .025 if now else .020007157295233967
                with h5py.File(path, "w") as f:
                    f.create_group("header").attrs.update(
                        aexp=aexp, omega_m=om, omega_b=ob, boxlen_ini=25., h0=67.36,
                        mass_sph=ob/om/a.SIDE**3, nstep_coarse=53, levelmin=8, nlevelmax=20)
                    add_oct(f, 12, np.zeros(3, int), np.ones(8)*ob/om, [2] if now and l else [])
                    if l and now:
                        add_oct(f, 13, np.array([0,1,0]), np.full(8, 2.*ob/om))
                        p = f.create_group("particles")
                        p["mass"] = np.full(6, (1-ob/om)/a.SIDE**3)
                        p["ptypep"] = np.zeros(6, int)
                        for i, x in enumerate([.5, 1.5, .5], 1):
                            p[f"x_{i}"] = np.full(6, x/a.SIDE)
                state = dict(model=label[0], step=53, aexp=aexp, checkpoint_bytes=path.stat().st_size,
                             sinks=0, active_stars=0, cumulative_births=0, particles=6 if now and l else 0)
                (run/"summary.json").write_text(json.dumps(state))
            ref = {m: dict(writer=paths[m+"5"].parents[1].name, refined_initial_cells=int(m == "l"),
                           totals={z: dict(volume_in_base_cells=int(m=="l" and z=="inner")/a.STRIDE)
                                   for z in a.ZONES}) for m in "lq"}
            with patch.object(a, "registration", return_value={0:2}), \
                 patch.object(a, "verify_l32_z39", return_value=paths["l5"]), \
                 patch.object(a, "verify_recovered_q39", return_value=paths["q5"]):
                result = a.run(root, ref)
                json.dumps(result, allow_nan=False)
                r = result["zones"]["inner"]
                self.assertEqual(r["selected"], 1)
                self.assertEqual(r["lcdm_refined_scores"]["needs_cdm"], 1)
                self.assertEqual(r["matched_with_control"]["fractional_mass_change"], dict(l=1., q=0.))
                self.assertEqual(r["unrefined_control"]["cells"], 7)
                self.assertEqual(r["unrefined_control"]["q_minus_l"], 0.)
                ref["l"]["totals"]["inner"]["volume_in_base_cells"] = 0.
                with self.assertRaises(AssertionError):
                    a.run(root, ref)

if __name__ == "__main__":
    unittest.main()
