"""Exercise both stellar clocks using compact, permuted RAMSES particle records."""
import hashlib
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import h5py
import numpy as np

from g451_population import snapshot, stellar_budget, transition


def output(base, n, ids, clocks):
    directory = base / f"output_{n:05d}"
    directory.mkdir()
    (directory / "COMPLETE").write_text(f"{n:05d}")
    labels = ("particles", "dark matter particles", "star particles", "sink particles",
              "cloud particles (including sinks)")
    (directory / f"header_{n:05d}.txt").write_text("".join(
        f"Total number of {name}\n{value}\n"
        for name, value in zip(labels, (len(ids), 0, len(ids), 0, 0), strict=True)))
    path = directory / f"data_{n:05d}.h5"
    a = n / 16.
    with h5py.File(path, "x") as f:
        f.create_group("header").attrs.update(ncpu=2, nstep_coarse=n*4, aexp=a,
                                               omega_m=.05, boxlen_ini=1., h0=70.)
        f.create_group("sinks").attrs.update(nsink=0, nindsink=0)
        p = f.create_group("particles")
        p.attrs.update(npart_total=len(ids), nstar_tot=len(ids))
        p["identity"] = np.array(ids, dtype="<i8")
        p["ptypep"] = np.ones(len(ids), dtype=int)
        p["birth_epoch"] = np.full(len(ids), -31.)
        p["tpp"] = np.array(clocks, dtype="<f8")
        p["indtab"] = np.zeros(len(ids), dtype="<f8")
        p["mass"] = p["mp0"] = np.full(len(ids), .01)
        p["metallicity"] = np.zeros(len(ids))
    t = a**2 * 365.25 * 86400. * 1.e6
    (directory / f"info_{n:05d}.txt").write_text(
        f"aexp={a}\nH0=70\nomega_m=.05\nunit_t={t}\nunit_l={t*1.e7/a}\nunit_d=1.e-28\n")
    return path


class ProperBirthClock(unittest.TestCase):
    def setUp(self):
        folder = TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.root = Path(folder.name)
        self.old = output(self.root, 1, [19], [-1.5])
        self.new = output(self.root, 2, [25, 19, 22], [-1., -1.5, -1.25])
        for rank, star, when in [(0, 25, "-1.0"), (1, 22, "-1.25D+00")]:
            (self.root / f"rank_{rank}.log").write_text(
                f"RAR_STELLAR_BIRTH_V1 5 20 3 {star} {when} 1 .01 1 1 0 0 0 0\n")

    def audit(self):
        return transition(self.old, self.new, 0, 2, self.root)

    def test_two_clocks_permuted_ids_and_saved_digest(self):
        audit = self.audit()
        old = np.array([(19, -31., .01, .01, 0.)], dtype="<i8,<f8,<f8,<f8,<f8")
        self.assertEqual(audit["before"]["star_sha256"], hashlib.sha256(old).hexdigest())
        self.assertEqual(audit["after"]["proper_birth_range_code"], [-1.5, -1.])
        budget = stellar_budget(self.new, audit)
        self.assertAlmostEqual(budget["active_star_birth_span_myr"], .5)
        del audit["after"]["proper_birth_range_code"]
        self.assertNotIn("active_star_birth_span_myr", stellar_budget(self.new, audit))

    def test_feedback_follows_identity_across_permutation(self):
        with h5py.File(self.old, "r+") as f:
            f["particles/indtab"][0] = .1
        with h5py.File(self.new, "r+") as f:
            f["particles/indtab"][:] = [.2, .0, .1]
        with self.assertRaisesRegex(ValueError, "feedback age regressed"):
            self.audit()
        with h5py.File(self.new, "r+") as f:
            f["particles/indtab"][1] = .1
        a = self.audit()
        self.assertEqual((a["advanced_old_stars"], a["advanced_new_stars"]), (0, 2))
        with h5py.File(self.new, "r+") as f:
            f["particles/indtab"][1] = .2
        b = self.audit()
        self.assertEqual(b["advanced_old_stars"], 1)
        for key in ("star_sha256", "proper_birth_sha256"):
            self.assertEqual(a["after"][key], b["after"][key])
        self.assertNotEqual(a["after"]["feedback_age_sha256"], b["after"]["feedback_age_sha256"])

    def test_no_loss_in_unprocessed_feedback_interval(self):
        for index in (1, 2):
            with h5py.File(self.new, "r+") as f:
                f["particles/mass"][index] = .008
            with self.assertRaisesRegex(ValueError, "mass loss without advancing"):
                self.audit()
            with h5py.File(self.new, "r+") as f:
                f["particles/indtab"][index] = .01
            self.audit()

    def test_feedback_cannot_lead_proper_age(self):
        with h5py.File(self.new, "r+") as f:
            f["header"].attrs["qumond_proper_time"] = -1.
            f["particles/indtab"][:] = [0., .5, .2]
        self.audit()
        with h5py.File(self.new, "r+") as f:
            f["particles/indtab"][2] = .26
        with self.assertRaisesRegex(ValueError, "beyond the proper stellar age"):
            self.audit()

    def test_feedback_age_storage(self):
        for age in (-1., np.nan, np.inf):
            with h5py.File(self.old, "r+") as f:
                f["particles/indtab"][0] = age
            with self.assertRaisesRegex(ValueError, "feedback age"):
                self.audit()
        for replacement in (None, np.zeros(1, dtype=np.float32), np.zeros(2)):
            with h5py.File(self.old, "r+") as f:
                if "indtab" in f["particles"]:
                    del f["particles/indtab"]
                if replacement is not None:
                    f["particles/indtab"] = replacement
            with self.assertRaisesRegex(ValueError, "feedback age"):
                self.audit()

    def test_old_star_must_keep_proper_birth(self):
        with h5py.File(self.new, "r+") as f:
            f["particles/tpp"][1] = -1.49
        with self.assertRaisesRegex(AssertionError, "changed birth data proper"):
            self.audit()

    def test_times_assigned_to_wrong_new_ids(self):
        with h5py.File(self.new, "r+") as f:
            f["particles/tpp"][:] = [-1.25, -1.5, -1.]
        with self.assertRaisesRegex(AssertionError, "birth ledger"):
            self.audit()

    def test_nonfinite_or_absent_clock(self):
        with h5py.File(self.old, "r+") as f:
            f["particles/tpp"][0] = np.nan
        with self.assertRaisesRegex(ValueError, "nonfinite proper"):
            snapshot(self.old, 0, 2)
        with h5py.File(self.old, "r+") as f:
            del f["particles/tpp"]
        with self.assertRaisesRegex(ValueError, "proper stellar birth clock"):
            snapshot(self.old, 0, 2)


if __name__ == "__main__":
    unittest.main()
