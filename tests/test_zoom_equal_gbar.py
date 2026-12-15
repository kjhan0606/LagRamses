"""Synthetic, irregularly spaced rings. No observational velocities."""
import json
from pathlib import Path
import sys
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "provenance/tools"))
from rar_zoom_equal_gbar import paired_features


def fixture():
    r = [1., 1.4, 2., 3., 4., 6.]
    def curve(log_bump):
        return dict(median_m_s2=(1.e-10*np.asarray(r)**-.8*10.**np.asarray(log_bump)).tolist())
    native = dict(curve(0.), max_width_kpc=[.1]*6, center_hits=[0]*6,
                  support=[dict(radii_kpc=r[i:i+3], disjoint_rings=True) for i in range(4)])
    cases = {}
    for key in ("base", "wide", "fine"):
        fields = dict(baryon=dict(median_m_s2=[1e-11,2e-11,3e-11,4e-11,2e-11,1e-11]),
                      halo=curve(0.), qumond=curve([0., -.02, 0., 0., .03, 0.]))
        source = dict(snapshot="synthetic", center_box=[.5]*3, physical_box_kpc=64.,
                      scale_factor=1., time_seconds=1., dark_component="cdm",
                      mesh=16 if key=="base" else 32, level=7 if key=="fine" else 6)
        cases[key] = dict(radii_kpc=r, fields=fields, source=source,
                          disc_normal=[0,0,1], major=[1,0,0], azimuths_rad=[0.,1.])
    return dict(native=native, cases=cases)


class EqualGbar(unittest.TestCase):
    def test_streaming_shift_after_pair_selection(self):
        from ramses_snapshot_units import M_PER_KPC
        d = fixture()
        baseline = paired_features(d,0.)
        radii = np.array(d["cases"]["base"]["radii_kpc"])
        native = d["native"]
        v2 = radii*M_PER_KPC*np.array(native["median_m_s2"])/1.e6
        # Double the log-acceleration signal of QUMOND in the streaming curve.
        speed = np.sqrt(v2)*10.**np.array([0.,-.02,0.,0.,.03,0.])
        rings = [dict(mean_vphi_km_s=v,gravity_v2_km2_s2=g,variance_vphi_km2_s2=0.,
                      thermal_support_km2_s2=g-v**2,radial_flux_term_km2_s2=0.,
                      vertical_flux_term_km2_s2=0.,gravity_minus_spatial_balance_km2_s2=0.)
                 for v,g in zip(speed,v2)]
        native["midplane_gas"] = dict(radii_kpc=radii.tolist(),rings=rings)
        def check():
            result = paired_features(d,0.)
            json.dumps(result,allow_nan=False)
            self.assertEqual(result["counts"],baseline["counts"])
            row, = result["pairs"]
            gas = row.pop("balanced_gas")
            self.assertEqual(row,baseline["pairs"][0])
            return gas
        gas = check()
        for case in gas["cases"].values():
            self.assertTrue(case["sign_reversed"])
            self.assertAlmostEqual(case["qumond_minus_native_dex"],-case["qumond_minus_streaming_dex"])
        self.assertAlmostEqual(gas["momentum_budget"]["contributions_dex"]["thermal"],
                               gas["streaming_minus_median_dex"])
        rings[0]["vertical_flux_term_km2_s2"] = None
        self.assertEqual(check()["momentum_budget"]["status"],"missing_terms")
        rings[1]["mean_vphi_km_s"] *= -1.
        self.assertEqual(check()["status"],"zero_or_reversing_rotation")
        native["midplane_gas"]["radii_kpc"].reverse()
        with self.assertRaisesRegex(ValueError,"Unmatched gas radii"):
            check()

    def test_projected_pair_on_fixed_baryon_windows(self):
        from rar_zoom_beam import measure
        from ramses_snapshot_units import M_PER_KPC
        d = fixture()
        old = paired_features(d,0.)
        r = np.array(d["cases"]["base"]["radii_kpc"])
        grid = np.linspace(.2,7.,69)
        phi = np.arange(64)*np.pi/32
        view = dict(indices=[10,20,30],inclination_deg=45.,beam_cov_kpc2=[[.01,0.],[0.,.01]])
        v = 60.+15*np.exp(-((grid[:,None]-4.)/.1)**2)
        los = v*np.cos(phi)*np.sin(np.pi/4)
        rho = np.ones_like(los)
        cells = np.zeros(los.shape+(2,),int)
        halo = 60.**2*1.e6*rho/(grid[:,None]*M_PER_KPC)
        q = halo*(v/60.)**2
        def profile(z):
            a = () if z is None else (len(z),)
            def slab(x):
                return np.broadcast_to(x,a+x.shape)
            beam = measure(grid,phi,view,slab(rho),slab(los),slab(cells),
                dict(native=slab(halo),halo=slab(halo),qumond=slab(q)),heights=z)
            f = beam["first_harmonic"]
            take = np.rint((r-.2)*10).astype(int)
            np.testing.assert_allclose(grid[take],r)
            for h in (f,f["all_angles"]):
                h["radii_kpc"] = r.tolist()
                for name in ("point_kms","convolved_kms"):
                    h[name] = {k:[values[i] for i in take] for k,values in h[name].items()}
            return dict(first_harmonic=f)
        obs = dict(beam=profile(None),slab=profile([-.08,0.,.08]))
        for case in d["cases"].values():
            case["azimuths_rad"] = phi.tolist()
        d["octants"] = dict.fromkeys(d["cases"],obs)
        def check():
            result = paired_features(d,0.)
            json.dumps(result,allow_nan=False)
            self.assertEqual(result["counts"],old["counts"])
            return result["pairs"][0]["balanced_projection"]["base"]
        result = check()
        self.assertAlmostEqual(result["all_minus_octants_dex"]["point"]["qumond_minus_halo"],0.)
        self.assertAlmostEqual(result["all_angles"]["stages"]["slab"]["gaps_dex"]["qumond_minus_gas"],0.)
        # An extra angular aperture with outward force affects only the dense estimate.
        dense = obs["slab"]["first_harmonic"]["all_angles"]
        dense["convolved_kms"]["halo"][2] = None
        self.assertIsNone(check()["all_minus_octants_dex"]["slab"]["qumond_minus_halo"])
        point = result["stages"]["point"]
        self.assertGreater(point["gaps_dex"]["qumond_minus_halo"],.1)
        for stage in result["stages"].values():
            self.assertAlmostEqual(stage["gaps_dex"]["qumond_minus_gas"],0.)
        self.assertLess(result["shifts_dex"]["beam"]["qumond_minus_halo"],0.)
        self.assertAlmostEqual(result["shifts_dex"]["thickness"]["qumond_minus_gas"],0.)
        obs["slab"]["first_harmonic"]["convolved_kms"]["gas"][1] = None
        shifts = check()["shifts_dex"]["thickness"]
        self.assertIsNone(shifts["qumond_minus_gas"])
        self.assertIsNotNone(shifts["qumond_minus_halo"])
        # Relative to a QUMOND bump of 15, gas has a true bump of 10.
        # The seventh harmonic adds 10 only on the eight-angle sample.
        feature = np.exp(-((grid[:,None]-4.)/.1)**2)
        los = ((60.+10*feature)*np.cos(phi)+10*feature*np.cos(7*phi))*np.sin(np.pi/4)
        obs["beam"] = profile(None)
        del obs["slab"]
        alias = check()
        self.assertTrue(alias["angular_sign_reversal"]["point"]["qumond_minus_gas"])
        self.assertFalse(alias["angular_sign_reversal"]["point"]["qumond_minus_halo"])
        self.assertIsNone(alias["angular_sign_reversal"]["point"]["halo_minus_native"])
        obs["beam"]["first_harmonic"]["radii_kpc"].reverse()
        with self.assertRaisesRegex(ValueError,"Unmatched projected radii"):
            check()

    def test_kuzmin_matched_centers(self):
        data = fixture()
        r = np.array([.25,1/np.sqrt(6.),.6,.9,2/np.sqrt(3.),2.])
        q = r/np.hypot(r,1.)
        for i, row in enumerate(data["native"]["support"]):
            row["radii_kpc"] = r[i:i+3].tolist()
        for strength in (1.e-14,.1,10.):
            total = strength/(1+r**2)
            baryon = q*total
            qumond = baryon*(.5+np.sqrt(.25+1/total))
            nfw = strength*(np.log1p(r)-r/(1+r))/r**2
            for case in data["cases"].values():
                case["radii_kpc"] = r.tolist()
                for name,field in (("baryon",baryon),("qumond",qumond),("halo",baryon+nfw)):
                    case["fields"][name]["median_m_s2"] = (1.2e-10*field).tolist()
            row, = paired_features(data,0.)["pairs"]
            for values in row["contrasts"].values():
                ratio = values["center_outer_minus_inner_dex"]
                self.assertAlmostEqual(ratio["baryon"],0.)
                self.assertAlmostEqual(ratio["empirical"],0.)
                self.assertGreater(ratio["qumond"],0.)
                self.assertLess(ratio["halo"],0.)
                excess = values["center_excess_outer_minus_inner_m_s2"]
                self.assertGreater(excess["qumond"],0.)
                self.assertLess(excess["halo"],0.)
                if strength < 1.e-10:
                    self.assertAlmostEqual(ratio["qumond"],.5*np.log10(2.),places=6)

    def test_signed_bends(self):
        out = paired_features(fixture(), 0.)
        json.dumps(out, allow_nan=False)
        self.assertEqual(out["counts"]["candidates"], 1)
        row, = out["pairs"]
        self.assertTrue(row["native_support_certified"])
        self.assertTrue(row["same_nonzero_gap_sign"])
        for result in row["contrasts"].values():
            self.assertAlmostEqual(result["inner_dex"]["qumond"], -.02)
            self.assertAlmostEqual(result["outer_dex"]["qumond"], .03)
            self.assertAlmostEqual(result["qumond_minus_control_dex"]["halo"], .05)

    def test_selection_and_masks(self):
        data = fixture()
        fields = data["cases"]["fine"]["fields"]
        fields["baryon"]["median_m_s2"][4] *= 10**.02
        self.assertEqual(paired_features(data, .019)["counts"]["outside_tolerance"], 1)
        fields["halo"]["median_m_s2"][4] *= 10**.1
        self.assertFalse(paired_features(data, .02)["pairs"][0]["same_nonzero_gap_sign"])
        fields["qumond"]["median_m_s2"][0] = 0.
        out = paired_features(data, .02)
        self.assertEqual(out["counts"]["matched"], 1)
        self.assertEqual(out["pairs"][0]["unsupported"], ["fine/qumond"])
        self.assertNotIn("contrasts", out["pairs"][0])
        fields["baryon"]["median_m_s2"][4] = -1.
        self.assertEqual(paired_features(data, .02)["counts"]["nonpositive_center"], 1)

    def test_sampling_and_inputs(self):
        data = fixture()
        data["native"]["max_width_kpc"] = [1.]*6
        self.assertFalse(paired_features(data, 0.)["pairs"][0]["native_support_certified"])
        data["native"]["max_width_kpc"] = [.1]*6
        data["native"]["center_hits"][3] = 1
        self.assertFalse(paired_features(data, 0.)["pairs"][0]["native_support_certified"])
        data["cases"]["wide"]["source"]["snapshot"] = "different"
        with self.assertRaisesRegex(ValueError, "snapshot"):
            paired_features(data, .01)
        with self.assertRaisesRegex(ValueError, "tolerance"):
            paired_features(fixture(), np.nan)

    def test_cross_window_leaf_reuse(self):
        from rar_zoom_cutout_compare import ring_leaf_labels
        data = fixture()
        native = data["native"]
        cells = np.stack((np.full(12,4),np.arange(12)),axis=1).reshape(6,2,2)
        # Same row on another level denotes a different leaf.
        cells[3,1] = [5,4]
        native.update(max_width_kpc=[1.]*6,distinct_leaves=[2]*6,
                      midplane_leaf_labels=ring_leaf_labels(cells,[3,1]))
        def pair():
            return paired_features(data,0.)["pairs"][0]
        row = pair()
        self.assertFalse(row["native_diagonal_bound_sufficient"])
        self.assertTrue(row["native_support_certified"])
        self.assertEqual(row["native_shared_leaves_between_windows"],0)
        # The outer window hits an inner leaf on a different ray. Neither
        # window has internal reuse. Each level and row must match.
        cells[3,1] = cells[2,0]
        for window in native["support"][1:3]:
            window["disjoint_rings"] = False
        native["midplane_leaf_labels"] = ring_leaf_labels(cells,[3,1])
        row = pair()
        self.assertEqual(row["native_shared_leaves_between_windows"],1)
        self.assertFalse(row["native_support_certified"])
        native["midplane_leaf_labels"] = ring_leaf_labels(cells,[4,0])
        with self.assertRaisesRegex(ValueError,"sampling counts"):
            pair()
        native["center_hits"][0] = 1
        native["support"][1]["disjoint_rings"] = True
        with self.assertRaisesRegex(ValueError,"triplet support"):
            pair()


class RadialMesh(unittest.TestCase):
    def test_crowded_interval(self):
        from rar_zoom_equal_gbar import radial_mesh_limits
        r = [1.,1.1,1.2,1.3,1.4,10.]
        out = radial_mesh_limits(r,64.)
        self.assertEqual(out["limiting_indices"],[0,4])
        self.assertAlmostEqual(out["necessary_width_below_kpc"],.4)
        self.assertEqual(out["first_level_not_excluded"],8)
        self.assertEqual(out["first_diagonal_safe_level"],11)
        row, = paired_features(fixture(),0.)["pairs"]
        self.assertEqual(row["mesh_limits"],radial_mesh_limits([1,1.4,2,3,4,6],64.))

    def test_exact_crossing_and_periodic_rays(self):
        from rar_zoom_equal_gbar import radial_mesh_limits
        self.assertEqual(radial_mesh_limits([1,2,3,4,5],32.)["first_level_not_excluded"],4)
        rng = np.random.default_rng(434)
        for count in (5,6,7,8,12):
            r = np.linspace(.5,6,count)
            out = radial_mesh_limits(r,32.)
            axes = rng.normal(size=(256,3))
            axes /= np.linalg.norm(axes,axis=1)[:,None]
            points = (rng.random((256,1,3))*32+axes[:,None,:]*r[None,:,None])%32
            for key in ("first_level_not_excluded","first_diagonal_safe_level"):
                level = out[key]-int(key=="first_level_not_excluded")
                cells = np.floor(points*2**level/32)
                separate = np.any(np.diff(cells,axis=1)!=0,axis=2).all(axis=1)
                self.assertTrue(np.all(separate==(key=="first_diagonal_safe_level")))

    def test_invalid_and_unreachable(self):
        from rar_zoom_equal_gbar import radial_mesh_limits
        for radii in ([1,1],[1,16],[0,2],[1,np.nan]):
            with self.assertRaises(ValueError):
                radial_mesh_limits(radii,32.)
        self.assertIsNone(radial_mesh_limits([1.,1.+1.e-8],32.)["first_diagonal_safe_level"])


class SampledMesh(unittest.TestCase):
    def test_ngc2403_geometry_and_phase(self):
        from rar_zoom_equal_gbar import sampled_mesh_limits
        case = fixture()["cases"]["base"]
        case["radii_kpc"] = [1.06,1.47,1.87,1.97,2.37,2.78]
        case["source"].update(physical_box_kpc=25000/.6736,level=18)
        case["azimuths_rad"] = [0.]
        result = sampled_mesh_limits(case)(range(6))
        self.assertIn([1.87,1.97],result["limiting_radii_kpc"])
        self.assertTrue(result["fine_disjoint"])
        self.assertFalse(result["base_disjoint"])
        case["source"]["center_box"][0] += .5/2**18
        shifted = sampled_mesh_limits(case)(range(6))
        self.assertTrue(shifted["base_disjoint"])

    def test_all_angles_against_direct_periodic_occupancy(self):
        from rar_zoom_equal_gbar import sampled_mesh_limits
        rng = np.random.default_rng(434)
        case = fixture()["cases"]["base"]
        for _ in range(12):
            x,y,z = np.linalg.qr(rng.normal(size=(3,3)))[0]
            phi = np.arange(32)*2*np.pi/32
            center = rng.uniform(.98,1.,3)
            case.update(major=x,disc_normal=z,azimuths_rad=phi)
            case["source"]["center_box"] = center
            result = sampled_mesh_limits(case)(range(6))
            dirs = np.outer(np.cos(phi),x)+np.outer(np.sin(phi),y)
            for level in range(1,12):
                occupied = set()
                overlap = False
                for radius in [0.,*case["radii_kpc"]]:
                    pts = (center + radius*dirs/64.)%1
                    ids = set(map(tuple,np.floor(pts*2**level)))
                    overlap |= not occupied.isdisjoint(ids)
                    occupied.update(ids)
                self.assertEqual(not overlap,level>=result["first_disjoint_level"])

    def test_unresolved_and_native_independence(self):
        from rar_zoom_equal_gbar import sampled_mesh_limits
        d = fixture()
        row, = paired_features(d,0.)["pairs"]
        self.assertIn("sampled_mesh",row)
        case = d["cases"]["base"]
        case["radii_kpc"][0] = 1.e-10
        result = sampled_mesh_limits(case)(range(6))
        self.assertIsNone(result["first_disjoint_level"])
        self.assertIn([0.,1.e-10],result["limiting_radii_kpc"])


class Interpolation(unittest.TestCase):
    def test_against_scipy_readout(self):
        from scipy.ndimage import map_coordinates
        from rar_zoom_equal_gbar import interpolation_weights
        rng = np.random.default_rng(434)
        grid = rng.normal(size=(9,)*3)
        pts = np.vstack([rng.uniform(0,8,(50,3)), [8,8,8], [0,3.5,2]])
        weights = interpolation_weights(pts,9)
        self.assertAlmostEqual(sum(weights.values()),1.)
        expected = map_coordinates(grid,pts.T,order=1,cval=np.nan).mean()
        self.assertAlmostEqual(sum(grid.flat[i]*w for i,w in weights.items()),expected)
        self.assertEqual(interpolation_weights([[8,8,8]],9),{728:1.})
        with self.assertRaises(ValueError):
            interpolation_weights([[8.01,0,0]],9)

    def test_distinct_cells_share_nodes(self):
        from rar_zoom_equal_gbar import interpolation_audit
        case = fixture()["cases"]["base"]
        case["source"].update(center_grid=[7.,7.,7.],cell_kpc=1.)
        case["azimuths_rad"] = [0.]
        case["radii_kpc"] = [1.25,1.75,3.]
        result = interpolation_audit(case)(range(3))
        self.assertFalse(result["disjoint"])
        row, = result["overlapping_pairs"]
        self.assertEqual(row["radii_kpc"],[1.25,1.75])
        self.assertEqual(row["common_nodes"],2)
        self.assertAlmostEqual(row["common_weight"],.5)

    def test_selection_and_legacy(self):
        d = fixture()
        ref = paired_features(d,0.)
        self.assertIsNone(ref["pairs"][0]["force_interpolation"]["base"])
        for case in d["cases"].values():
            meta = case["source"]
            meta.update(cell_kpc=64/2**meta["level"],center_grid=[meta["mesh"]/2-.5]*3)
        updated = paired_features(d,0.)
        self.assertEqual(updated["counts"],ref["counts"])
        data = updated["pairs"][0]["force_interpolation"]
        self.assertFalse(data["base"]["disjoint"])
        for a,b in zip(data["base"]["overlapping_pairs"],data["wide"]["overlapping_pairs"],strict=True):
            self.assertEqual(a["radii_kpc"],b["radii_kpc"])
            self.assertEqual(a["common_nodes"],b["common_nodes"])
            self.assertAlmostEqual(a["common_weight"],b["common_weight"])
        json.dumps(updated,allow_nan=False)

    def test_pilot_diagonal_counterexample(self):
        from rar_zoom_equal_gbar import interpolation_audit
        case = fixture()["cases"]["base"]
        case.update(radii_kpc=[1.87,1.97],azimuths_rad=[0.],
                    major=np.ones(3)/np.sqrt(3),disc_normal=np.array([1.,-1.,0.])/np.sqrt(2))
        dx = 25000/.6736/2**20
        # Place the midpoint of the two samples at a force node on level 20.
        center = 128-1.92*case["major"]/dx
        self.assertLess(dx*np.sqrt(3),.1)
        case["source"].update(center_grid=center,cell_kpc=dx,mesh=256)
        row, = interpolation_audit(case)(range(2))["overlapping_pairs"]
        self.assertEqual(row["common_nodes"],1)
        self.assertAlmostEqual(row["common_weight"],(1-.05/(dx*np.sqrt(3)))**3)
        case["source"].update(center_grid=2*center+.5,cell_kpc=dx/2,mesh=512)
        self.assertTrue(interpolation_audit(case)(range(2))["disjoint"])
