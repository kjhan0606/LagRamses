import unittest

import numpy as np

from ddo154_fixed_field import KPC_CM
from ddo52_vector_grid import (GAP, MESHES, REDUCTIONS, disc_plane_force_components,
                               summarize, sweep)
from ddo52_vector_response import local_projection


class VectorGrid(unittest.TestCase):
    def test_nested(self):
        force = np.random.default_rng(7).normal(size=(3, 16, 16, 16))
        args = force, np.arange(1., 4.), {"unit_length_cm": 16*KPC_CM}
        old = disc_plane_force_components(*args)
        new = disc_plane_force_components(*args, nphi=1024)
        for a, b in zip(old, new):
            np.testing.assert_array_equal(a, b[:, ::16])

    def test_opposite_sides(self):
        radial = np.full((3, 1024), 1e-11)
        tangent = radial * 0.3
        field = local_projection(radial, tangent)
        field[1] *= 1 + 0.1*np.cos(2*np.pi*np.arange(1024)/1024)
        for row in sweep((radial, tangent, field)):
            if row["selection"] == "full_ring":
                self.assertAlmostEqual(row[GAP], 0)
            elif row["selection"] == "positive_major_axis":
                self.assertGreater(row[GAP], 0)
            else:
                self.assertLess(row[GAP], 0)
        field[0, 1] = np.nan
        with self.assertRaises(ValueError):
            list(sweep((radial, tangent, field)))

    def test_drift_and_bridge(self):
        radial = np.full((3, 1024), 1e-11)
        base = list(sweep((radial, radial, radial)))
        rows = [dict(r, weighting=w, mesh=m) for w in REDUCTIONS for m in MESHES for r in base]
        refs = [r.copy() for r in rows if r["mesh"] == 256 and r["nphi"] == 64]
        for row in rows:
            row[GAP] = (row["mesh"]-256)/128 + (row["nphi"]-64)/64
        for ref in refs:
            ref[GAP] = 0
        drift = summarize(rows, refs)
        self.assertEqual(len(drift), 36)
        self.assertEqual(drift[0]["last_change_dex"], 2)
        self.assertFalse(drift[0]["same_sign"])
        self.assertEqual(drift[3]["last_change_dex"], 12)
        with self.assertRaises(ValueError):
            summarize(rows[:-1]+rows[:1], refs)
        refs[-1]["vector_dex"] += 1e-6
        with self.assertRaises(AssertionError):
            summarize(rows, refs)

    def test_inward_constraint_and_reversal(self):
        from ddo52_vector_grid import sector_bound, sector_rows
        b = np.array([[2., 4.], [3., 5.]])
        q = np.array([[6., 1.], [5., 6.]])
        gap, halo, error = sector_bound(b, q)
        np.testing.assert_allclose([gap, halo, error], [[2, -4], [3, 0], [1, 3]])
        np.testing.assert_allclose(sector_bound(b[::-1], q[::-1]), [-gap, halo, error])
        radial = np.ones((3, 1024))
        field = radial + 2
        field[1, np.cos(2*np.pi*np.arange(1024)/1024) > 0] += 4
        rows = list(sector_rows((radial, radial*0, field)))
        self.assertEqual(len(rows), 9)
        for row in rows:
            self.assertEqual(row["min_max_error_m_s2"], 2 if row["angle_arcsec"] == 72 else 0)

    def test_archived_medians(self):
        import csv
        from ddo52_vector_grid import RESULTS, sector_bound, sha256
        path = RESULTS / "ddo52_fixed_field_1657967/primary_azimuthal_sensitivity.csv"
        self.assertEqual(sha256(path), "4f6205644053ce0f72eb031a7135decfe2c289aa7a8aa76b40225c32ccdc61a0")
        with path.open() as f:
            table = {(r["weighting"], r["model"], r["selection"]):
                     [float(r[f"g_{k}_m_s2"]) for k in ("left", "centre", "right")]
                     for r in csv.DictReader(f)}
        for w, expected in (("natural", [0.303786, -2.403648, 0.365879]),
                            ("robust", [0.100676, -2.874488, 0.325633])):
            def pair(model):
                return np.array([table[w, model, side+"_major_axis"] for side in ("positive", "negative")])
            b = pair("newtonian")
            for model in ("dc14_plus_baryons", "nfw_plus_baryons"):
                np.testing.assert_allclose(sector_bound(b, pair(model))[2], 0, atol=1e-26)
            gap, halo, error = sector_bound(b, pair("qumond"))
            np.testing.assert_allclose(gap*5e11, expected, rtol=0, atol=5e-7)
            np.testing.assert_allclose(error*1e12, np.abs(expected), rtol=0, atol=5e-7)
            self.assertTrue(np.all(np.diff(halo*np.square([36, 72, 108])) > 0))

    def test_axis_witness(self):
        from ddo52_vector_grid import axis_fit
        r = np.arange(1., 4.)
        b = np.ones((3, 2))*1e-12
        q = b + np.array([10., 2., 1.])[:, None]*1e-12
        self.assertFalse(axis_fit(r, 60, b, q)["attained"])
        self.assertAlmostEqual(axis_fit(r, 60, b, q)["lower_kms"], 0)
        with self.assertRaises(ValueError):
            axis_fit(r, 60, b, -q)
        with self.assertRaises(ValueError):
            axis_fit(r, 60, b*[100, 1], q)

    def test_archived_axis(self):
        from ddo52_vector_grid import axis_fit, RESULTS, M_PER_KPC, sha256
        path = RESULTS / "ddo52_outer_1746240/products/forces.npz"
        self.assertEqual(sha256(path), "56b4f10707359d82dd2486e389eedad18c9c1498ea203ef31d093d6024af595d")
        with np.load(path) as data:
            selected = np.isin(data["angle_arcsec"], [36, 72, 108])
            np.testing.assert_allclose(data["azimuth_rad"][[0,32]], [0, np.pi])
            r = data["radius_kpc"][selected]
            for w, expected in (("natural", 2.146313), ("robust", 2.281363)):
                b, q = [data[w+"_"+m+"_inward_m_s2"][selected][:, [0,32]]
                        for m in ("newtonian", "qumond")]
                fit = axis_fit(r, 55.1, b, q)
                self.assertTrue(fit["attained"])
                self.assertAlmostEqual(fit["lower_kms"], expected, places=6)
                scale = np.sin(np.deg2rad(55.1))*np.sqrt(r[:, None]*M_PER_KPC)/1000
                residual = (np.sqrt(q)-np.sqrt(b+fit["halo_m_s2"][:, None]))*scale*[1,-1]
                np.testing.assert_allclose(residual[:, 0], residual[:, 1])
                self.assertAlmostEqual(np.max(abs(residual-fit["systemic_kms"])), expected, places=6)
                swap = axis_fit(r, 55.1, b[:, ::-1], q[:, ::-1])
                self.assertAlmostEqual(swap["systemic_kms"], -fit["systemic_kms"])

    def test_archived_axis_pressure(self):
        import csv
        from ddo52_vector_grid import axis_fit, RESULTS, M_PER_KPC, sha256, PRIMARY
        path = RESULTS / "ddo52_hi_refit_1746289/products/comparison.csv"
        self.assertEqual(sha256(path), "39f2a2406fcebabed02ba3d37c11c059617446d882724e52fe05037c5aae8e74")
        with path.open() as stream:
            rows = [row for row in csv.DictReader(stream) if float(row["radius_arcsec"]) in PRIMARY]
        np.testing.assert_array_equal([float(row["radius_arcsec"]) for row in rows], PRIMARY)
        predictions = {"published": (2.166554, 2.298942), "refit": (2.154690, 2.289709),
                       "same_recipe_published_inputs": (2.171563, 2.307172)}
        with np.load(RESULTS / "ddo52_outer_1746240/products/forces.npz") as data:
            selected = np.isin(data["angle_arcsec"], PRIMARY)
            r = data["radius_kpc"][selected]
            for index, w in enumerate(("natural", "robust")):
                b, q = [data[w+"_"+m+"_inward_m_s2"][selected][:, [0,32]]
                        for m in ("newtonian", "qumond")]
                cold = axis_fit(r, 55.1, b, q)
                for label, expected in predictions.items():
                    drift = np.array([float(row["vadrift_"+label+"_km_s"]) for row in rows])
                    fit = axis_fit(r, 55.1, b, q, drift_kms=drift)
                    self.assertTrue(fit["attained"])
                    self.assertAlmostEqual(fit["lower_kms"], expected[index], places=6)
                    scale = r[:, None]*M_PER_KPC/1e6
                    def speed(g):
                        return np.sqrt(scale*g-drift[:, None]**2)
                    residual = (speed(q)-speed(b+fit["halo_m_s2"][:, None]))*np.sin(np.deg2rad(55.1))*[1,-1]
                    np.testing.assert_allclose(residual[:, 0], residual[:, 1])
                    ratio = np.sqrt(q*scale).sum(axis=1)/speed(q).sum(axis=1)
                    np.testing.assert_allclose(residual[:, 0], cold["shift_kms"]*ratio)
                    self.assertAlmostEqual(np.max(abs(residual-fit["systemic_kms"])), expected[index], places=6)
                for bad in ([1,2], [-1,2,3], [0,np.nan,0], [0,100,0]):
                    with self.assertRaises(ValueError):
                        axis_fit(r, 55.1, b, q, drift_kms=bad)

    def test_continuous_flow(self):
        from ddo52_vector_grid import annular_flow
        def field(r, t):
            return annular_flow(r, t, [36,72,108], 18, [1,-3,3])
        r = np.linspace(0,135,2701)
        t = np.linspace(-np.pi,np.pi,len(r))
        u,v = field(r,t)
        self.assertLessEqual(np.max(np.hypot(u,v)),3+1e-12)
        np.testing.assert_allclose(field([0,18,54,90,126],1.),0)
        # Polar divergence multiplied by radius, away from the origin.
        r,t = r[1:],t[1:]
        h = 1.e-5
        div = ((r+h)*field(r+h,t)[0]-(r-h)*field(r-h,t)[0]
               +field(r,t+h)[1]-field(r,t-h)[1])/(2*h)
        np.testing.assert_allclose(div,0,atol=1.e-8)
        with self.assertRaises(ValueError):
            annular_flow(1.,0.,[36,72],19,[1,2])

    def test_flow_matches_both_sides(self):
        from ddo52_vector_grid import RESULTS, axis_fit, annular_flow, PRIMARY, M_PER_KPC
        with np.load(RESULTS / "ddo52_outer_1746240/products/forces.npz") as data:
            use = np.isin(data["angle_arcsec"], PRIMARY)
            r = data["radius_kpc"][use]
            for w, peak in (("natural",2.616970),("robust",2.781635)):
                b,q = [data[w+"_"+m+"_inward_m_s2"][use][:,[0,32]] for m in ("newtonian","qumond")]
                fit = axis_fit(r,55.1,b,q)
                self.assertTrue(fit["attained"])
                self.assertAlmostEqual(max(abs(fit["flow_kms"])),peak,places=6)
                theta = np.arange(64)*np.pi/32
                vr,vt = annular_flow(np.array(PRIMARY)[:,None],theta,PRIMARY,18,fit["flow_kms"])
                p = np.sin(np.deg2rad(55.1))
                los = p*(vr*np.sin(theta)+vt*np.cos(theta))
                np.testing.assert_allclose(los[:,8],los[:,0]/2)
                np.testing.assert_allclose(los[:,16],0,atol=1.e-12)
                scale = np.sqrt(r[:,None]*M_PER_KPC)*p*np.array([1,-1])/1000
                predicted = scale*np.sqrt(b+fit["halo_m_s2"][:,None])+fit["systemic_kms"]+los[:,[0,32]]
                np.testing.assert_allclose(predicted,scale*np.sqrt(q),rtol=0,atol=1.e-12)

    def test_antipodal_separation(self):
        from ddo52_vector_grid import RESULTS, axis_fit, PRIMARY
        with np.load(RESULTS / "ddo52_outer_1746240/products/forces.npz") as data:
            use = np.isin(data["angle_arcsec"], PRIMARY)
            r = data["radius_kpc"][use]
            for w, expected in (("natural",[11.254393,11.443987,14.848389]),
                                ("robust",[11.121460,11.502708,15.098959])):
                for j in [0,8]:
                    theta = data["azimuth_rad"][[j,j+32]]
                    b,q = [data[w+"_"+m+"_inward_m_s2"][use][:,[j,j+32]] for m in ("newtonian","qumond")]
                    h = axis_fit(r,55.1,b,q)["halo_m_s2"]
                    np.testing.assert_allclose(np.sqrt(b+h[:,None]).sum(axis=1),np.sqrt(q).sum(axis=1))
                    if j == 0:
                        major = h
                    else:
                        np.testing.assert_allclose(h*1e12,expected,atol=5e-7,rtol=0)
                        self.assertTrue(np.all(h < major))
                    u = np.sin(theta+.7)*np.sin(theta)+3*np.cos(theta-.4)*np.cos(theta)
                    self.assertAlmostEqual(u[0],u[1])

    def test_angular_projection(self):
        from ddo52_vector_grid import alternating
        theta = np.arange(8)*np.pi/4
        # A tangential perturbation alone has four independent coefficients
        # on the two non-minor diameters at 0 and 45 degrees.
        modes = np.stack([f(m*theta) for m in (1,2) for f in (np.cos,np.sin)],axis=1)
        self.assertEqual(np.linalg.matrix_rank((modes*np.cos(theta)[:,None])[[0,1,4,5]]),4)
        for projection in (np.sin(theta),np.cos(theta)):
            np.testing.assert_allclose(alternating(12+projection*modes.T),0,atol=1e-14)
        self.assertAlmostEqual(alternating(np.cos(3*theta)*np.cos(theta)),.5)
        with self.assertRaises(ValueError):
            alternating(theta[:-1])

    def test_halo_enclosure(self):
        from ddo52_vector_grid import four_diameters, alternating, M_PER_KPC
        rng = np.random.default_rng(52)
        b = rng.uniform(-1,3,(50,8))*1e-12
        r = np.linspace(1,5,len(b))
        for extra in (0,1e-12,1e-10):
            q = b+np.maximum(0,-b.min(axis=1,keepdims=True))+extra+1e-20
            result = four_diameters(r,55.1,b,q)
            np.testing.assert_allclose(result["alt_gap_kms"],0,atol=1e-12)
            u = np.sqrt(q*r[:,None]*M_PER_KPC)/1000*np.sin(np.deg2rad(55.1))*np.cos(np.arange(8)*np.pi/4)
            np.testing.assert_allclose(result["alt_qumond_kms"],alternating(u),atol=1e-12)

    def test_archived_four_diameters(self):
        from ddo52_vector_grid import RESULTS, four_diameters, PRIMARY, alternating_bend
        from ddo52_vector_grid import alternating, third_mode_cost, M_PER_KPC
        with np.load(RESULTS / "ddo52_outer_1746240/products/forces.npz") as data:
            use = np.isin(data["angle_arcsec"],PRIMARY)
            np.testing.assert_allclose(data["azimuth_rad"][::8],np.arange(8)*np.pi/4)
            for w, expected in (("natural",[-1.017200,-.536443,0,.480757]),
                                ("robust",[-1.508652,-.811703,0,.696949])):
                b,q = [data[w+"_"+m+"_inward_m_s2"][use][:,::8] for m in ("newtonian","qumond")]
                result = four_diameters(data["radius_kpc"][use],55.1,b,q)
                np.testing.assert_allclose([x[1] for x in result.values()],expected,atol=5e-7,rtol=0)

                lo, hi = alternating_bend(PRIMARY,result)
                self.assertLess(lo,hi)
                self.assertAlmostEqual(hi, -.719560 if w=="natural" else -.939704, places=6)

                self.assertTrue(np.all(b>0))
                cost = third_mode_cost(PRIMARY,55.1,result)
                bounds = ([.40894,.41089,.42138,.42188] if w=="natural" else
                          [.53405,.54065,.54628,.55112])
                np.testing.assert_allclose([cost[k+"_kms"] for k in
                    ("bend_cost_lo","bend_cost_hi","rings_cost_lo","rings_cost_hi")],
                    bounds,atol=1.5e-5,rtol=0)
                # Directly add the two components of a third harmonic
                # to the baryonic speed. Check all three F values.
                phi = np.arange(8)*np.pi/4
                speed = np.sqrt(b*data["radius_kpc"][use,None]*M_PER_KPC)/1000
                amp = cost["floor_flow_kms"][:,None]
                los = ((speed+amp*np.cos(3*phi))*np.cos(phi)
                       -amp*np.sin(3*phi)*np.sin(phi))*np.sin(np.deg2rad(55.1))
                np.testing.assert_allclose(alternating(los),result["alt_qumond_kms"],atol=1e-13)

    def test_uniform_frame_shift(self):
        from ddo52_vector_grid import frame_test, centre_vector, COUNTS
        force = np.indices((8,)*3).astype(float)
        np.testing.assert_allclose(centre_vector(force),3.5)
        theta = np.arange(COUNTS[-1])*2*np.pi/COUNTS[-1]
        radial = np.stack([np.cos(theta),np.sin(theta),np.zeros_like(theta)])
        c = np.array([.3,-.2,.5])*1.e-11
        g = np.ones((3,len(theta)))*1.e-11
        row = frame_test((g-c@radial,g,2*g-3*c@radial),[c,3*c],np.arange(1.,4.),55.)
        np.testing.assert_allclose([row["relative_lo_kms"],row["relative_hi_kms"]],0,atol=1e-12)
        bad = frame_test((g,g,g),[c,10*c],np.arange(1.,4.),55.)
        self.assertIsNone(bad["relative_hi_kms"])
