"""Check sink and cloud populations with the actual capacities at each G451 output."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import h5py
import numpy as np

from g451_l13_restart import audit
from g451_population import PENDING, snapshot


def write_output(folder, step, slots, n):
    index = f"{step:05d}"
    output = folder / f"output_{index}"
    output.mkdir(parents=True)
    (folder / "effective.nml").write_text(f"&SINK_PARAMS\n nsinkmax={slots}\n/\n")
    (output / "COMPLETE").write_text(index)
    labels = ["particles", "dark matter particles", "star particles",
              "sink particles", "cloud particles (including sinks)"]
    (output / f"header_{index}.txt").write_text("".join(
        f"Total number of {name}\n{count}\n"
        for name, count in zip(labels, [n, 0, 0, n, n], strict=True)))
    epoch = .01 * step
    summary = dict(step=step, aexp=epoch, particles=n, active_stars=0,
                   cumulative_births=0, sinks=n, nonzero_particle_epochs=0,
                   active_stellar_mass_code=0., active_initial_stellar_mass_code=0.)
    (folder / "summary.json").write_text(json.dumps(summary))
    path = output / f"data_{index}.h5"
    with h5py.File(path, "w") as data:
        data.create_group("header").attrs.update(ncpu=1, nstep_coarse=step, aexp=epoch)
        sinks = data.create_group("sinks")
        sinks.attrs.update(nsink=n, nindsink=n, agn_state_schema=2, agn_rt_enabled=0)
        particles = data.create_group("particles")
        particles.attrs.update(npart_total=n, nstar_tot=0)
        particles["ptypep"] = np.full(n, 2, dtype=np.int32)
        particles["identity"] = -np.arange(1, n + 1, dtype="<i8")
        particles["mp0"] = particles["birth_epoch"] = np.zeros(n)
        particles["mass"] = sinks["msink"] = np.full(n, .125)
        sinks["idsink"] = np.arange(1, n + 1)
        for key in PENDING:
            sinks[key] = np.zeros(n)
    return path


class SinkCapacity(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.parent, self.child = (Path(tmp.name) / name for name in ("parent", "child"))

    def examine(self, old, new, slots=2000, planned=2000):
        write_output(self.parent, 1, *old)
        path = write_output(self.child, 2, slots, new)
        (self.child / "rank_0.log").touch()
        policy = dict(ranks=1, expected_cdm=0, nstepmax=2, sink_capacity=planned)
        # Omit only the independent stellar table and physical units checks.
        with patch("g451_l13_restart.check_snapshot"), patch("g451_l13_restart.stellar_budget"):
            return audit("q", self.parent, path, self.child, policy)["population"]

    def test_ninth_sink_across_expansion(self):
        record = self.examine((8, 8), 9)
        self.assertEqual(record["new_sink_ids"], [9])
        self.assertEqual(record["after"]["cloud_count"], [1] * 9)

    def test_empty_parent_to_full_workspace(self):
        self.assertEqual(len(self.examine((8, 0), 2000)["new_sink_ids"]), 2000)

    def test_expanded_parent(self):
        self.assertEqual(self.examine((2000, 9), 10)["new_sink_ids"], [10])

    def test_parent_boundary_does_not_inherit_new_slots(self):
        with self.assertRaisesRegex(ValueError, "black hole counters"):
            self.examine((8, 9), 10)

    def test_child_overflow(self):
        with self.assertRaisesRegex(ValueError, "black hole counters"):
            self.examine((8, 0), 2001)

    def test_policy_mismatch(self):
        with self.assertRaisesRegex(ValueError, "capacity"):
            self.examine((8, 0), 9, planned=8)

    def test_legacy_default_and_invalid_cloud(self):
        path = write_output(self.parent, 1, 2000, 9)
        with self.assertRaisesRegex(ValueError, "black hole counters"):
            snapshot(path, 0, 1)
        with h5py.File(path, "r+") as data:
            data["particles/identity"][8] = -10
        with self.assertRaisesRegex(ValueError, "invalid sink index"):
            snapshot(path, 0, 1, sink_capacity=2000)


if __name__ == "__main__":
    unittest.main()
