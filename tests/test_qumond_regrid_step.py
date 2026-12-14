"""Exercise the adaptive run verifier with complete and corrupted receipts."""

from pathlib import Path
import tempfile
import unittest

import numpy as np

from check_qumond_regrid_step import verify


def stage_receipts(run):
    ix = np.indices((2, 2, 2)).reshape(3, -1).T
    base = np.zeros((8, 13))
    base[:, 0], base[:, 1] = np.arange(1, 9), 1
    base[:, 2:5], base[:, 5], base[:, 6] = (ix + .5) / 2, .5, 1
    base[:, 10] = .001
    refined = base.copy()
    refined[:, 0], refined[:, 1] = np.arange(9, 17), 2
    refined[:, 2:5], refined[:, 5] = (ix + .5) / 4, .25
    refined_mesh = np.vstack((base[1:, :], refined))
    lines = []
    publication = 0

    def publish(step, clock, cells, write_faces=False):
        nonlocal publication
        prefix = run / f"composite_epoch_{publication:05d}"
        if write_faces:
            np.savetxt(prefix.with_name(prefix.name + "_faces.tsv"), [[1, 2, 1, .25, .5]])
        header = f"# constants 1 1 0 0 0\n# epoch {step} {clock}\n"
        with prefix.with_name(prefix.name + "_leaf.tsv").open("w") as stream:
            stream.write(header)
            np.savetxt(stream, cells)
        lines.append(f"RAR_QUMOND_PUBLICATION_V1 {step} {clock} {len(cells)} 10 10 1e-11 2e-11 0 0 {cells[0,10]}")
        publication += 1

    current = base.copy()
    publish(0, 0., current)
    for step in range(24):
        dt = .01
        start, stop = step * dt, (step + 1) * dt
        updated = current.copy()
        updated[:, 10] = stop
        publish(step, stop, updated)
        lines.append(f"RAR_QUMOND_EVOLVE_END_V1 {step} {start} {stop} {dt} 1")
        kicks = []
        for phase, source in enumerate((current, updated)):
            rows = np.zeros((len(source), 17))
            rows[:, 0], rows[:, 1:3], rows[:, 5], rows[:, 6:9] = phase, source[:, :2], dt/2, source[:, 10:13]
            kicks.append(rows[::-1])
        np.savetxt(run / f"gravity_kicks_{step:05d}.tsv", np.vstack(kicks))

        current = updated
        if step in (3, 4):
            after = (refined_mesh if step == 3 else base).copy()
            after[:, 10] = 2 * stop
            for direction, cells in (("before", current), ("after", after)):
                table = run / f"gas_regrid_{step:05d}_{direction}.tsv"
                gas = np.zeros((len(cells), 18))
                gas[:, 0], gas[:, 4] = 1., 4.
                indices = np.floor(cells[:, 2:5] / cells[:, 5, None])
                with table.open("w") as stream:
                    stream.write(f"# remap {step} {stop} 1 1 {gas.shape[1]}\n")
                    np.savetxt(stream, np.column_stack((cells[:, 1], indices, gas)))
            publish(step, stop, after, write_faces=True)
            created, destroyed = int(step == 3), int(step == 4)
            lines.append(f"RAR_QUMOND_REGRID_V1 {step} {stop} {created} {destroyed} {len(current)} {len(after)}")
            lines.append(f"RAR_QUMOND_REGRID_INVENTORY_V1 {step} {stop} " + "0 "*8 + "\n" + "0 "*10)
            current = after
    (run / "run.log").write_text("\n".join(lines))


class QumondRegridVerifierTest(unittest.TestCase):
    def test_inconsistent_gravity_publication(self):
        with tempfile.TemporaryDirectory() as tmp:
            run = Path(tmp)
            stage_receipts(run)
            log = run / "run.log"
            text = log.read_text()
            log.write_text(text.replace("0 0 0.001", "0 0 0.002", 1))
            with self.assertRaisesRegex(AssertionError, "Field RMS"):
                verify(run)
            log.write_text(text.replace("0.04 1 0 8 15", "0.04 2 1 8 15"))
            with self.assertRaisesRegex(ValueError, "Physical mesh"):
                verify(run)

    def test_native_receipt_shape_and_rejection_of_a_stale_next_kick(self):
        with tempfile.TemporaryDirectory() as tmp:
            run = Path(tmp)
            stage_receipts(run)
            result = verify(run)
            self.assertEqual([(r["grids_created"], r["grids_destroyed"]) for r in result["regrids"]],
                             [(1, 0), (0, 1)])
            self.assertEqual(result["regrids"][0]["maximum_local_inventory_residual"], 0.)
            # Transfer equal energy between two common volumes, leaving
            # the mass and global energy unchanged.
            gas_path = run / "gas_regrid_00003_after.tsv"
            original = gas_path.read_text()
            rows = np.loadtxt(gas_path)
            rows[0, 8] += 1.
            rows[1, 8] -= 1.
            with gas_path.open("w") as stream:
                stream.write(original.splitlines()[0] + "\n")
                np.savetxt(stream, rows)
            with self.assertRaisesRegex(ValueError, "Local remap conservation failed"):
                verify(run)
            gas_path.write_text(original)
            kick_path = run / "gravity_kicks_00004.tsv"
            kick = np.loadtxt(kick_path)
            kick[kick[:, 0] == 0, 6] = .04
            np.savetxt(kick_path, kick)
            with self.assertRaises(AssertionError):
                verify(run)


class AccelerationTest(unittest.TestCase):
    def test_common_volume_vectors(self):
        from check_qumond_regrid_step import force_change
        before = {(1,0,0,0):np.array([1.,0.,0.])/8, (1,1,0,0):np.zeros(3)}
        after = {(1,1,0,0):np.array([0.,3.,0.])/8}
        for i,j,k in np.ndindex(2,2,2):
            after[(2,i,j,k)] = np.array([1.,(-1.)**i,0.])/64
        stats = force_change(before,after)
        self.assertEqual(stats["refined"]["rms_change_code"],0.)
        self.assertEqual(stats["refined"]["fine_partition_rms_change_code"], 1.)
        self.assertAlmostEqual(stats["all"]["fine_partition_rms_change_code"], np.sqrt(5))
        self.assertEqual(force_change(after,before)["coarsened"]["fine_partition_rms_change_code"], 1.)
        self.assertEqual(stats["unchanged"]["rms_change_code"],3.)
        self.assertIsNone(stats["unchanged"]["rms_change_over_before"])
        self.assertAlmostEqual(stats["all"]["rms_change_code"],3/np.sqrt(2))
        self.assertEqual(force_change(after,before)["coarsened"]["rms_change_code"],0.)

    def test_stale_source_at_fixed_mass(self):
        from check_qumond_regrid_step import force_inventory
        state = np.zeros((2,13))
        state[:,1],state[:,5],state[:,6] = 1.,.5,1.
        state[:,2:5] = [[.25,.25,.25],[.75,.25,.25]]
        gas = {(1,0,0,0):[.125],(1,1,0,0):[.125]}
        force_inventory(state[::-1],gas)
        state[:,6] = [.9,1.1]
        with self.assertRaises(AssertionError):
            force_inventory(state,gas)


if __name__ == "__main__":
    unittest.main()
