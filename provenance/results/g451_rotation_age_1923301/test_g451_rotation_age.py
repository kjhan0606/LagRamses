"""Synthetic, dimensioned checks for the elapsed-time comparison."""
import hashlib
import json
from pathlib import Path
import tempfile
import unittest

from g451_rotation_age import CENTRE, RADII, SITES, compare, contrast, main, read_epoch
from ramses_snapshot_units import expansion_rate_kms_per_kpc
from zoom_paired_ages import elapsed_myr
from contextlib import redirect_stdout
from io import StringIO


def fixture(folder, stage, a, step):
    folder.mkdir()
    frames, states, geometry, phases, expansions = {}, {}, {}, {}, {}
    paths, records = [], []
    for m, matter in (("l", .315), ("q", .0493017)):
        cosmo = a, 67.36, matter, 1-matter, 0.
        h = expansion_rate_kms_per_kpc(*cosmo)
        duration = elapsed_myr(*cosmo)
        root = folder / f"g451_{stage}_{m}_11/output_00001"
        root.mkdir(parents=True)
        info = root / "info_00001.txt"
        info.write_text(f"aexp={a}\nH0=67.36\nomega_m={matter}\nomega_l={1-matter}\n"
                        f"omega_k=0\nnstep_coarse={step}\n")
        records.append(f"{hashlib.sha256(info.read_bytes()).hexdigest()}  {info}")
        paths.append(str(root/"data_00001.h5"))
        centre = [.501, .5, .5] if m == "l" else [.497, .5, .5]
        states[m] = dict(aexp=a, step=step, active_stars=0, births=0, sinks=0, box_kpc=512.,
                         Myr_since_z99=duration, peaks={"tag": dict(xyz_box=centre)})
        phases[m] = dict(step=step, aexp=a)
        geometry[m] = dict(epoch=a, H_kms_per_kpc=h)
        # Opposite spin directions are allowed across models. An unresolved
        # 2 kpc sample breaks the QUMOND interval even for perfect streaming.
        rings = [dict(r_kpc=r, vphi_kms=5. if m == "l" else -4., sigma_phi_kms=1.,
                      vr_kms=-h*r, vr_rms_kms=h*r, max_cell_kpc=.2,
                      centre_hits=int(m == "q" and r == 2. and stage == "extend")) for r in RADII]
        frames[m] = dict(selections={"tag": "peak"}, profiles={
            "peak": dict(rings=rings, xyz_box=centre, j_kpc_kms=[0., 0., 1.])})
        dilation = .9 if m == "l" else 1.1
        sites = {k: dict(cells=c, proper_over_H=dilation, peculiar_over_H=dilation-1,
                         principal_proper_over_H=[.7, 1., 1.3]) for k, c in SITES.items()}
        expansions[m] = dict(aexp=a, step=step, cell_kpc=2., H_kms_kpc=h, sites=sites)
    data = dict(conditions=phases, centre_rings=frames, spheres=geometry,
                fixed_sites=dict(centres={"g451": CENTRE}, expansion=expansions))
    (folder/"measurements.json").write_text(json.dumps(data))
    (folder/"report.json").write_text(json.dumps(dict(stage=stage, z=1/a-1, scope="pair", models=states)))
    (folder/"sources.sha256").write_text("\n".join(records))
    (folder/"snapshots.txt").write_text(" ".join([stage, *paths]))
    return read_epoch(folder, stage)


class GasClockTest(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.early, _ = fixture(self.root/"g451_pair_update_1899844", "extend", .016713407728917315, 480)
        self.late, _ = fixture(self.root/"g451_pair_update_1890162", "step621", .020007157295233967, 621)
        self.source = self.root/"g451_pair_update_1914530"
        self.current, curves = fixture(self.source, "z39", .025, 779)
        self.rotation = self.root/"rotation.json"
        self.rotation.write_text(json.dumps(curves))

    def evaluate(self):
        return compare(self.current["l"], self.early["q"], self.late["q"], self.current["q"])

    def test_full_comparison_without_interpolation(self):
        buf = StringIO()
        with redirect_stdout(buf):
            main(self.root, self.rotation, "1914530")
        result = json.loads(buf.getvalue())
        self.assertEqual(result["closest_q_stage"], "extend")
        self.assertAlmostEqual(result["closest_abs_offset_over_l_elapsed"], .0064, delta=.0002)
        self.assertAlmostEqual(result["q_minus_l_elapsed_myr"]["extend"], -.33, delta=.01)
        self.assertEqual(result["common_resolved_radii_proper_kpc"], [.5, 1., 4., 8.])
        self.assertEqual(result["common_streaming_pairs_by_q_stage"]["extend"], [[.5, 1.], [4., 8.]])
        site = result["fixed_region_l_minus_q"]["trace"]["rms_growth_over_H"]
        self.assertAlmostEqual(site["earlier_q"], -.2)
        self.assertTrue(site["sign_agrees_at_all_three_samples"])
        ring = result["tagged_peak_l_minus_q"]["1.0"]
        self.assertEqual(ring["abs_vphi_kms"]["same_z"], 1.)
        self.assertEqual(ring["radial_mean_over_HR"]["earlier_q"], 0.)

    def test_wrong_control_label(self):
        self.early["q"]["stage"] = "step621"
        with self.assertRaisesRegex(ValueError, "bracket"):
            self.evaluate()

    def test_no_extrapolation(self):
        self.early["q"]["elapsed_myr"] = self.current["l"]["elapsed_myr"] + .1
        with self.assertRaisesRegex(ValueError, "bracket"):
            self.evaluate()

    def test_header_cannot_be_exchanged_for_another_clock(self):
        source = self.source / "report.json"
        report = json.loads(source.read_text())
        report["models"]["q"]["Myr_since_z99"] = report["models"]["l"]["Myr_since_z99"]
        source.write_text(json.dumps(report))
        with self.assertRaisesRegex(ValueError, "Elapsed"):
            read_epoch(self.source, "z39")

    def test_fixed_centre_survives_peak_motion(self):
        data = self.source / "measurements.json"
        tables = json.loads(data.read_text())
        tables["fixed_sites"]["centres"]["g451"][0] += 1
        data.write_text(json.dumps(tables))
        with self.assertRaisesRegex(ValueError, "coordinates"):
            read_epoch(self.source, "z39")

    def test_no_unmeasured_gas_rate_after_birth(self):
        data = self.source / "measurements.json"
        tables = json.loads(data.read_text())
        del tables["fixed_sites"]["expansion"]["l"]
        data.write_text(json.dumps(tables))
        with self.assertRaisesRegex(ValueError, "Missing pre-stellar"):
            read_epoch(self.source, "z39")
        report = self.source / "report.json"
        metadata = json.loads(report.read_text())
        metadata["models"]["l"]["births"] = 1
        report.write_text(json.dumps(metadata))
        self.current, _ = read_epoch(self.source, "z39")
        self.assertIsNone(self.evaluate()["fixed_region_l_minus_q"])
        self.assertTrue(self.evaluate()["tagged_peak_l_minus_q"])

    def test_equal_redshift_source_is_checked(self):
        self.rotation.write_text("{}")
        with self.assertRaisesRegex(ValueError, "sealed"):
            main(self.root, self.rotation, "1914530")

    def test_indeterminate_or_reversed_difference(self):
        self.assertIsNone(contrast([1., 2., None], 3.))
        for value in (2., 3.):
            self.assertFalse(contrast([1., value, 1.], 2.)["sign_agrees_at_all_three_samples"])


if __name__ == "__main__":
    unittest.main()
