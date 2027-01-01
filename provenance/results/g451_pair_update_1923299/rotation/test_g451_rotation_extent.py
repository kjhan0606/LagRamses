"""Test radial limits before interpreting individual gas samples as rotation."""
import hashlib
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

from g451_rotation_extent import check_expansion, snapshot_rate, streaming_intervals, summarize


def ring(radius, vphi, *, cell=0.10, radial=1., dispersion=1., centre_hits=0):
    return dict(r_kpc=radius, vphi_kms=vphi, max_cell_kpc=cell, vr_rms_kms=radial,
                sigma_phi_kms=dispersion, centre_hits=centre_hits)


class GasStreamingTests(unittest.TestCase):
    def test_equal_epochs_do_not_allow_swapping_the_two_backgrounds(self):
        with TemporaryDirectory() as temp:
            root = Path(temp)
            paths, records = [], []
            report, data = {"models": {}}, {"spheres": {}}
            for model, matter in (("l", .315), ("q", .049)):
                folder = root / f"g451_z39_{model}_123" / "output_00005"
                folder.mkdir(parents=True)
                header = folder / "info_00005.txt"
                header.write_text(f"aexp = .025\nnstep_coarse = 99\nH0 = 70\nomega_m = {matter}\n"
                                  f"omega_l = {1.-matter}\nomega_k = 0\n")
                paths.append(str(folder / "data_00005.h5"))
                records.append(f"{hashlib.sha256(header.read_bytes()).hexdigest()}  {header}")
                report["models"][model] = dict(aexp=.025, step=99)
                data["spheres"][model] = dict(H_kms_per_kpc=.07 * (matter * 40**3 + 1. - matter)**.5)
            (root / "sources.sha256").write_text("\n".join(records))
            (root / "snapshots.txt").write_text("z39 " + " ".join(paths))
            check_expansion(root, "z39", report, data)
            data["spheres"]["q"] = data["spheres"]["l"]
            with self.assertRaisesRegex(ValueError, "model header"):
                check_expansion(root, "z39", report, data)
            header.write_text("aexp = .025")
            with self.assertRaisesRegex(ValueError, "source"):
                check_expansion(root, "z39", report, data)

    def test_snapshot_header_must_match_state(self):
        with TemporaryDirectory() as temp:
            path = Path(temp) / "data_00005.h5"
            path.with_name("info_00005.txt").write_text(
                "aexp = 0.25\nnstep_coarse = 77\nH0 = 70\nomega_m = 1\nomega_l = 0\nomega_k = 0\n")
            self.assertAlmostEqual(snapshot_rate(path, dict(aexp=.25, step=77)), .56)
            for bad in (dict(aexp=.25, step=78), dict(aexp=.2, step=77)):
                with self.assertRaisesRegex(ValueError, "header"):
                    snapshot_rate(path, bad)

    def test_paired_summary_uses_each_expansion_rate_and_the_tagged_frame(self):
        report = dict(stage="z39", scope="pair", z=39., models={})
        data = dict(centre_rings={}, conditions={}, spheres={})
        for model, step, rate, sign in (("l", 20, 3., 1.), ("q", 25, .5, -1.)):
            centre = [.4, .5, .6]
            report["models"][model] = dict(aexp=.025, step=step, active_stars=0, births=0, sinks=0,
                Myr_since_z99=40., peaks={"tag": {"xyz_box": centre}})
            data["conditions"][model] = dict(aexp=.025, step=step)
            data["spheres"][model] = dict(epoch=.025, H_kms_per_kpc=rate)
            rings = [dict(ring(r, sign*2., radial=0., dispersion=.1), vr_kms=0.) for r in (1., 2.)]
            frame = dict(xyz_box=centre, j_kpc_kms=[0., 0., sign], rings=rings)
            data["centre_rings"][model] = dict(selections={"tag":"full"}, profiles={"full":frame})
        result = summarize(report, data, "z39")
        self.assertEqual(result["common_tagged_streaming_samples_proper_kpc"], [])
        for model, expected in (("l", None), ("q", 2.)):
            branch = result["models"][model]
            self.assertEqual(branch["radial_velocity_frame"], "proper")
            self.assertEqual(branch["profiles"]["full"]["outermost_interval_sample_proper_kpc"], expected)
        data["spheres"]["l"]["H_kms_per_kpc"] = .8
        self.assertEqual(summarize(report, data, "z39")["common_tagged_streaming_samples_proper_kpc"], [(1., 2.)])
        data["spheres"]["l"]["epoch"] = .02
        with self.assertRaisesRegex(ValueError, "different epochs"):
            summarize(report, data, "z39")

    def test_signed_intervals_end_at_gaps_and_reversals(self):
        result = streaming_intervals([
            ring(.25, 5., cell=.2), ring(.5, 5.), ring(1., 5.),
            ring(2., -5.), ring(4., -5.), ring(8., -5., radial=5.),
            ring(16., -5.), ring(32., -5., centre_hits=1),
        ])
        self.assertEqual(result["intervals"], [
            dict(direction=1, sampled_radii_proper_kpc=[.5, 1.]),
            dict(direction=-1, sampled_radii_proper_kpc=[2., 4.]),
        ])
        self.assertEqual(result["isolated_samples"], [dict(radius_proper_kpc=16., direction=-1)])
        self.assertEqual(result["outermost_interval_sample_proper_kpc"], 4.)
        self.assertEqual(result["samples"][0]["flags"], ["radial_resolution"])
        self.assertEqual(result["samples"][-1]["flags"], ["centre_cell"])

    def test_single_streaming_sample_sits_outside_an_interval(self):
        result = streaming_intervals([ring(.25, 2., dispersion=3.),
                                      ring(.50, 2.), ring(1., 0.)])
        self.assertIsNone(result["outermost_interval_sample_proper_kpc"])
        self.assertEqual(result["isolated_samples"], [dict(radius_proper_kpc=.50, direction=1)])

    def test_invalid_radii_or_velocities(self):
        for bad in ([ring(.25, 1.), ring(.25, 2.)], [ring(.5, float("nan"))]):
            with self.subTest(rings=bad), self.assertRaises(ValueError):
                streaming_intervals(bad)

    def test_expansion_can_dominate_coherent_peculiar_streaming(self):
        rings = [dict(ring(r, 2., radial=0., dispersion=.1), vr_kms=0.) for r in (1., 2.)]
        self.assertEqual(streaming_intervals(rings)["outermost_interval_sample_proper_kpc"], 2.)
        result = streaming_intervals(rings, hubble_kms_per_kpc=3.)
        self.assertEqual(result["intervals"], [])
        self.assertEqual([r["vr_rms_kms"] for r in result["samples"]], [3., 6.])

    def test_proper_radial_scatter_survives_cancellation_of_the_mean(self):
        rings = [dict(ring(r, -2., radial=((3. * r)**2 + .25)**.5), vr_kms=-3. * r)
                 for r in (1., 2.)]
        result = streaming_intervals(rings, hubble_kms_per_kpc=3.)
        self.assertEqual(result["intervals"], [
            dict(direction=-1, sampled_radii_proper_kpc=[1., 2.])])
        for sample in result["samples"]:
            self.assertEqual(sample["vr_mean_proper_kms"], 0.)
            self.assertAlmostEqual(sample["vr_rms_kms"], .5)

    def test_proper_radial_frame_requires_consistent_first_and_second_moments(self):
        rings = [dict(ring(1., 2., radial=1.), vr_kms=-1.5)]
        with self.assertRaisesRegex(ValueError, "Inconsistent peculiar radial velocity moments"):
            streaming_intervals(rings, hubble_kms_per_kpc=3.)


if __name__ == "__main__":
    unittest.main()
