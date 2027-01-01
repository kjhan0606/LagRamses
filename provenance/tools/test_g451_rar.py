"""Exercise the reader, stellar frame, baryon solve and two RAR channels together."""
import json
from pathlib import Path
import tempfile
import unittest

import h5py
import numpy as np

from g451_rar import common_rings, pair
from rar_zoom_source import CHILD
from ramses_snapshot_units import M_PER_KPC


def fixture(path, q, *, radial=False, pressure_curvature=0., level=5, refined=False, cell_kpc=1.,
            rotation_scale=1.):
    # The two models have the same physical grid and stellar positions.
    # Bulk velocities, stellar IDs, native gravity and rotation differ.
    om = .05 if q else .3
    n = 2**level
    centre = n/2 + np.array([.34,-.06,.08])
    bulk = np.array([5.,-2.,7.])*(1 if q else -1)
    with h5py.File(path,"w") as f:
        base = level - int(refined)
        f.create_group("header").attrs.update(aexp=1.,boxlen_ini=.0007*n*cell_kpc,h0=70.,
            omega_m=om,omega_b=.05,omega_l=1-om,omega_k=0.,levelmin=base,nlevelmax=level,boxlen=1.,nboundary=0,
            gamma=5/3,qumond_force_enabled=int(q),qumond_source_generation=12,nstep_coarse=12)
        p = f.create_group("particles")
        p.attrs["npart_total"] = 4 if q else 5
        p["mass"] = [.001/om]*4+([] if q else [.8])
        p["identity"] = np.arange(11,15) if q else np.arange(1,6)
        p["ptypep"] = [1]*4+([] if q else [0])
        stars = np.array([[.2,0,0],[0,.2,0],[-.2,0,0],[0,-.2,0]])
        if not q:
            stars = np.vstack((stars,[0.,0.,0.]))
        if refined:
            coarse = np.indices((n//4,)*3).reshape(3,-1).T
            ancestor = f.create_group(f"amr/level_{base}")
            ancestor["son_flag"] = np.ones(8*len(coarse), dtype=int)
            for i in range(3):
                ancestor[f"xg_{i+1}"] = (2*coarse[:,i]+1.)/(n//2)
            f[f"hydro/level_{base}/uold_1"] = np.full(8*len(coarse), .04/om)
        parent = np.indices((n//2,)*3).reshape(3,-1).T
        cell = (2*parent[:,None,:]+CHILD).reshape(-1,3)+.5
        x = cell-centre
        octs = f.create_group(f"amr/level_{level}")
        octs["son_flag"] = np.zeros(len(x),dtype=int)
        gas = f.create_group(f"hydro/level_{level}")
        gravity = f.create_group(f"gravity/level_{level}")
        v = (2 if q else 1)*(x if radial else rotation_scale*np.cross([0.,0.,1.],x))+bulk
        rho = np.full(len(x),.04/om)
        gas["uold_1"] = rho
        radius_squared = np.sum(x[:, :2]**2, axis=1)
        pressure_over_density = 2. + pressure_curvature*(radius_squared.max() - radius_squared)
        gas["uold_5"] = rho*(1.5*pressure_over_density + .5*np.sum(v*v, axis=1))
        for i in range(3):
            p[f"x_{i+1}"] = (stars[:,i]+centre[i])/n
            p[f"v_{i+1}"] = np.cross([0.,0.,1.],stars)[:,i]+bulk[i]
            octs[f"xg_{i+1}"] = (2*parent[:,i]+1.)/n
            gas[f"uold_{i+2}"] = rho*v[:,i]
            gravity[f"f_{i+1}"] = -(3. if q else 1.)*x[:,i]+bulk[i]


class PairTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.paths = {m:Path(tmp.name)/(m+".h5") for m in ("l","q")}
        for m,p in self.paths.items():
            fixture(p,m=="q")

    def run_pair(self, ids=None):
        return pair(self.paths,ids or dict(l=1,q=11),[2.4,3.4,4.4],link=1.,count=2,
                    level=5,size=16,angles=64)

    def test_both_channels(self):
        output = self.run_pair()
        json.dumps(output,allow_nan=False)
        self.assertEqual(len(output["common_streaming_rings"]),3)
        l,q = output["models"].values()
        for a,b,c in zip(l["rings"],q["rings"],output["common_streaming_rings"],strict=True):
            self.assertGreater(a["vphi_kms"],0.)
            self.assertAlmostEqual(b["vphi_kms"]/a["vphi_kms"],2.)
            self.assertAlmostEqual(b["g_grav"]/a["g_grav"],3.)
            for grid in ("base","fine","wide"):
                self.assertGreater(a["g_bar"][grid],0.)
                self.assertAlmostEqual(b["g_bar"][grid]/a["g_bar"][grid],1.)
                key = "fixed_source_qumond_acceleration_m_s2"
                self.assertAlmostEqual(b[key][grid]/a[key][grid], 1.)
                terms = c["gravity_decomposition_dex"][grid]
                self.assertAlmostEqual(terms["different_realized_baryons"], 0.)
                self.assertAlmostEqual(terms["native_difference"], np.log10(3.))
                self.assertAlmostEqual(sum(terms[k] for k in
                    ("fixed_lcdm_baryons", "different_realized_baryons",
                     "native_qumond_minus_fixed_source")), terms["native_difference"])
                path = c["lcdm_cutout_path_dex"][grid]
                self.assertLess(path["remove_cdm"], 0.)
                self.assertAlmostEqual(sum(path.values()), terms["fixed_lcdm_baryons"])
                self.assertAlmostEqual(a["fixed_source_newtonian_baryon_acceleration_m_s2"][grid],
                                       a["g_bar"][grid])
                self.assertNotIn("fixed_source_newtonian_total_acceleration_m_s2", b)
            for channel,factor in (("gravity",3.),("rotation",4.)):
                r = c["q_minus_l_dex"][channel]
                self.assertAlmostEqual(r["fine"],np.log10(factor),places=10)
                self.assertLessEqual(r["min"],r["fine"])
                self.assertGreaterEqual(r["max"],r["fine"])

    def test_relative_gravity_includes_the_model_background(self):
        output = self.run_pair()
        for model, omega_m in (("l", .3), ("q", .05)):
            for ring in output["models"][model]["rings"]:
                radius = ring["radius_kpc"]
                background = 70.**2 * (1.5 * omega_m - 1.) * radius / M_PER_KPC
                relative = ring["g_grav"] + background
                np.testing.assert_allclose(ring["background_inward_m_s2"], background, rtol=1e-12)
                np.testing.assert_allclose(ring["g_grav_relative_m_s2"], relative, rtol=1e-12)
                self.assertAlmostEqual(ring["vc_relative_kms"]**2,
                                       relative * radius * M_PER_KPC / 1e6)
                for mesh in ("base", "fine", "wide"):
                    residuals = ring["residuals_dex"]
                    self.assertAlmostEqual(residuals["relative_gravity"][mesh] - residuals["gravity"][mesh],
                                           np.log10(relative / ring["g_grav"]))

    def test_outward_relative_acceleration_has_no_equivalent_circular_speed(self):
        with h5py.File(self.paths["q"], "r+") as handle:
            for axis in range(1, 4):
                handle[f"gravity/level_5/f_{axis}"][:] = 0.
        result = self.run_pair()["models"]["q"]
        for ring in result["rings"]:
            self.assertEqual(ring["g_grav"], 0.)
            self.assertLess(ring["g_grav_relative_m_s2"], 0.)
            self.assertIsNone(ring["vc_relative_kms"])
            self.assertTrue(all(v is None for v in ring["residuals_dex"]["relative_gravity"].values()))

    def test_physical_sink_enters_fixed_qumond_source(self):
        ref = self.run_pair()["models"]["l"]["rings"][0]
        with h5py.File(self.paths["l"], "r+") as f:
            sinks = f.create_group("sinks")
            sinks.attrs["nsink"] = 1
            sinks["idsink"] = [1]
            sinks["msink"] = [.01]
            for i in (1, 2, 3):
                sinks[f"xsink_{i}"] = [np.mean(f[f"particles/x_{i}"][:4])]
        ring = self.run_pair()["models"]["l"]["rings"][0]
        self.assertEqual(ring["g_bar"], ref["g_bar"])
        self.assertGreater(ring["g_sink"]["fine"], 0.)
        key = "fixed_source_qumond_acceleration_m_s2"
        self.assertGreater(ring[key]["fine"], ref[key]["fine"])
        for component in ("newtonian_baryon", "newtonian_total"):
            newtonian = f"fixed_source_{component}_acceleration_m_s2"
            self.assertGreater(ring[newtonian]["fine"], ref[newtonian]["fine"])

    def test_incomplete_fixed_source_leaves_native_rar_available(self):
        output = self.run_pair()["models"]
        output["q"]["rings"][0]["fixed_source_qumond_residual_dex"]["fine"] = None
        ring, *_ = common_rings(output)
        self.assertAlmostEqual(ring["q_minus_l_dex"]["gravity"]["fine"], np.log10(3.))
        self.assertEqual(set(ring["gravity_decomposition_dex"]), {"base", "wide"})

    def test_midplane_momentum_terms(self):
        fixture(self.paths["l"], False, pressure_curvature=.25)
        result = pair(self.paths, dict(l=1, q=11), [2.4, 4.2, 6.0], link=1., count=2,
                      level=5, size=16, angles=64)
        inner, middle, outer = [r["radial_momentum"] for r in result["models"]["l"]["rings"]]
        for endpoint in (inner, outer):
            self.assertIsNone(endpoint["radial_stencil"])
            self.assertIsNone(endpoint["thermal_support_km2_s2"])
            self.assertIsNone(endpoint["gravity_minus_midplane_terms_km2_s2"])
        self.assertTrue(middle["radial_stencil"]["disjoint_rings"])
        self.assertFalse(middle["radial_stencil"]["overlaps_centre_cell"])
        self.assertGreater(middle["thermal_support_km2_s2"], 0.)
        velocity_terms = ("streaming_v2_km2_s2", "azimuthal_variance_km2_s2",
                          "thermal_support_km2_s2", "radial_momentum_flux_km2_s2",
                          "gravity_minus_midplane_terms_km2_s2")
        self.assertAlmostEqual(sum(middle[key] for key in velocity_terms),
                               middle["density_weighted_gravity_v2_km2_s2"])
        q_momentum = result["models"]["q"]["rings"][1]["radial_momentum"]
        self.assertAlmostEqual(q_momentum["thermal_support_km2_s2"], 0.)
        for sample in middle["vertical_samples"]:
            self.assertLess(sample["azimuths_with_three_distinct_leaves"], sample["azimuths"])
            self.assertIsNone(sample["vertical_flux_term_km2_s2"])
            self.assertIsNone(sample["gravity_minus_spatial_terms_km2_s2"])

    def test_resolved_vertical_momentum_flux(self):
        for m, path in self.paths.items():
            fixture(path, m == "q", radial=True, cell_kpc=.25)
        result = pair(self.paths, dict(l=1, q=11), [.45, 1.05, 1.65], link=1., count=2,
                      level=5, size=16, angles=64)
        for model in result["models"].values():
            inner, middle, outer = [ring["radial_momentum"] for ring in model["rings"]]
            for endpoint in (inner, outer):
                self.assertIsNone(endpoint["vertical_samples"][0]["gravity_minus_spatial_terms_km2_s2"])
            narrow, wide = middle["vertical_samples"]
            for sample in (narrow, wide):
                self.assertEqual(sample["azimuths_with_three_distinct_leaves"], 64)
                vertical = sample["vertical_flux_term_km2_s2"]
                self.assertLess(vertical, 0.)
                self.assertAlmostEqual(sample["gravity_minus_spatial_terms_km2_s2"] + vertical,
                                       middle["gravity_minus_midplane_terms_km2_s2"])
            self.assertAlmostEqual(narrow["vertical_flux_term_km2_s2"] / wide["vertical_flux_term_km2_s2"], 1.)

    def test_radial_motion(self):
        fixture(self.paths["q"],True,radial=True)
        output = self.run_pair()
        self.assertFalse(output["common_streaming_rings"])
        for r in output["models"]["q"]["rings"]:
            self.assertIn("azimuthal_streaming_not_dominant",r["flags"])

    def test_proper_expansion_can_dominate_weak_stellar_frame_rotation(self):
        fixture(self.paths["l"], False, rotation_scale=.02)
        output = self.run_pair()
        self.assertFalse(output["common_streaming_rings"])
        model = output["models"]["l"]
        self.assertEqual(model["radial_velocity_frame"], "proper")
        self.assertAlmostEqual(model["hubble_kms_per_kpc"], .07)
        for ring in model["rings"]:
            self.assertGreater(abs(ring["vphi_kms"]), max(ring["vr_rms_peculiar_kms"], ring["sigma_phi_kms"]))
            self.assertGreater(ring["vr_rms_kms"], abs(ring["vphi_kms"]))
            self.assertAlmostEqual(ring["hubble_speed_kms"], .07 * ring["radius_kpc"])
            self.assertAlmostEqual(ring["vr_mean_proper_kms"],
                                   ring["vr_mean_peculiar_kms"] + ring["hubble_speed_kms"])
            self.assertEqual(ring["radial_momentum"]["radial_velocity_frame"], "peculiar")
            self.assertIn("azimuthal_streaming_not_dominant", ring["flags"])
        self.assertTrue(all(not ring["flags"] for ring in output["models"]["q"]["rings"]))

    def test_selection(self):
        result = self.run_pair(dict(l=None,q=None))
        self.assertFalse(result["common_streaming_rings"])
        self.assertEqual(result["models"]["q"]["available_ids"],[11])
        with self.assertRaisesRegex(ValueError,"absent"):
            self.run_pair(dict(l=1,q=1))

    def test_epoch_and_force(self):
        with h5py.File(self.paths["q"],"r+") as f:
            f["header"].attrs["aexp"] = .98
        with self.assertRaisesRegex(ValueError,"Unmatched"):
            self.run_pair()
        with h5py.File(self.paths["q"],"r+") as f:
            f["header"].attrs["qumond_source_generation"] = 11
        with self.assertRaisesRegex(ValueError,"Stale"):
            self.run_pair()

    def test_switch_models(self):
        self.paths["l"],self.paths["q"] = self.paths["q"],self.paths["l"]
        with self.assertRaisesRegex(ValueError,"gravity flag"):
            self.run_pair()
