import json
import unittest

import numpy as np

from test_zoom_halo_transfer import fixture
from rar_zoom_source import forces
from rar_zoom_octants import compare


class ZoomOctants(unittest.TestCase):
    def test_cdm_angles_and_frames(self):
        _,d = fixture()
        phi = np.arange(16)*np.pi/8
        d["azimuths_rad"] = phi.tolist()
        g = np.ones((6,16))*1.e-11
        for key,a in (("baryon",g),("qumond",2*g),("halo",2*g)):
            d["fields"][key] = dict(inward_m_s2=a.tolist(),median_m_s2=np.median(a,axis=1).tolist())
        d["centre_acceleration_m_s2"] = {k:[0.,0.,0.] for k in d["fields"]}
        def measure():
            return compare(d,55.,[0,1,2])["frames"]
        self.assertEqual(measure()["relative"]["angular_shift_kms"],0.)
        total = 2*g
        total[1] += .4e-11*np.cos(3*phi)
        d["fields"]["halo"]["inward_m_s2"] = total.tolist()
        frames = measure()
        self.assertGreater(abs(frames["relative"]["angular_shift_kms"]),.1)
        np.testing.assert_allclose(frames["relative"]["q_minus_mean_kms"],0.,atol=1.e-12)
        d["centre_acceleration_m_s2"]["halo"] = [3.e-11,0.,0.]
        self.assertIsNone(measure()["box"]["q_minus_full_kms"])
        self.assertEqual(measure()["relative"],frames["relative"])
        with self.assertRaises(ValueError):
            compare(d,55.,[0,1,1])

    def test_translation_in_real_solver(self):
        n = 32
        x,y,z = np.indices((n,)*3)-16
        dark = 1.e6*np.exp(-((x-1.)**2+y*y+z*z)/25.)
        stars = 1.e7*np.exp(-(x*x+y*y+5*z*z)/40.)
        meta = dict(mesh=n,cell_kpc=.5,center_grid=[16.]*3,scale_factor=1.,
                    wave=None,dark_component="cdm",mass_msun=dict(cdm=dark.sum()),snapshot="synthetic")
        d = forces(stars,dark,meta,[1.,2.,3.],[0,0,1],[1,0,0])
        self.assertGreater(d["centre_acceleration_m_s2"]["halo"][0],0)
        frames = compare(d,55.,[0,1,2])["frames"]
        json.dumps(frames,allow_nan=False)
        for row in frames.values():
            self.assertAlmostEqual(row["q_minus_full_kms"]+row["angular_shift_kms"],row["q_minus_mean_kms"])
        self.assertNotEqual(frames["box"]["full"],frames["relative"]["full"])

    def test_projected_components_and_support(self):
        from rar_zoom_octants import gas_comparison
        a = np.arange(8)*np.pi/4
        x = np.column_stack([np.cos(a),np.sin(a),np.zeros_like(a)])
        z = np.array([0.,0.,1.])
        velocity = np.zeros((3,8,3))
        velocity[1] = (6*np.cos(3*a)[:,None]*np.cross(z,x)
                       +2*np.sin(3*a)[:,None]*x+5*np.cos(4*a)[:,None]*z)
        ids = np.column_stack([np.ones(24),np.arange(24)]).reshape(3,8,2)
        g = np.full((3,8),1.e-11)
        def run():
            return gas_comparison(np.array([1.,2.,3.]),60.,velocity,x,z,g,ids,[1,25])
        row = run()
        for key,value in (("tangential",3*np.sqrt(.75)),("radial",-np.sqrt(.75)),
                          ("vertical",2.5),("total",2.5+np.sqrt(3))):
            self.assertAlmostEqual(row["gas"][key]["bend_kms"],value)
        self.assertAlmostEqual(row["gas_minus_native_kms"],2.5+np.sqrt(3))
        velocity[:] += [20,-5,6]
        self.assertAlmostEqual(run()["gas_minus_native_kms"],2.5+np.sqrt(3))
        ids[1,0] = ids[0,3]
        self.assertIsNone(run()["gas_minus_native_kms"])
        ids[1,0] = [1,25]
        self.assertEqual(run()["centre_hits"],1)
        self.assertIsNone(run()["gas_minus_native_kms"])
        ids[1,0] = [1,8]
        g[2,2] = -1.e-11
        self.assertIsNone(run()["gas_minus_native_kms"])

    def test_three_cutouts_with_native_gas(self):
        from pathlib import Path
        import tempfile
        import h5py
        from test_rar_zoom_force_convergence import write_snapshot
        from rar_zoom_cutout_compare import compare as cutouts
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/"test.h5"
            write_snapshot(path,5,1.)
            with h5py.File(path,"a") as h:
                h["header"].attrs.update(omega_m=.315,gamma=5./3)
                for j,u in enumerate([1.,1.,2.,3.,10.],1):
                    h[f"hydro/level_5/uold_{j}"] = np.full(32**3,u)
                h["particles/mass"] = [.1,.1]
                h["particles/ptypep"] = [0,1]
                for j in (1,2,3):
                    h[f"particles/x_{j}"] = [.5,.5]
            view = dict(indices=[0,1,2],inclination_deg=55.,systemic_kms=[.8,1.6,2.4])
            args = (path,[.5]*3,5,16,[.6,1.,1.5],[0,0,1],[1,0,0])
            out = cutouts(*args,view=view)
            json.dumps(out,allow_nan=False)
            native = out["native"]["octants"]
            self.assertEqual(native["distinct_leaves"],24)
            np.testing.assert_allclose(native["gas_los_kms"],0.,atol=1.e-12)
            for row in out["octants"].values():
                self.assertIsNotNone(row["qumond_minus_gas_kms"])
                self.assertAlmostEqual(row["qumond_minus_gas_kms"],row["frames"]["relative"]["qumond"]["bend_kms"])
            with self.assertRaises(ValueError):
                cutouts(*args,view=dict(view,inclination_deg=95.))
            dense = np.linspace(.2,1.5,14)
            beam_view = dict(view,azimuths=128,indices=[4,7,9],beam_cov_kpc2=[[.0016,0.],[0.,.0016]])
            output = cutouts(*args[:4],dense.tolist(),*args[5:],view=beam_view)
            json.dumps(output,allow_nan=False)
            self.assertEqual(len(output["cases"]["base"]["azimuths_rad"]),128)
            for row in output["octants"].values():
                beam = row["beam"]
                self.assertAlmostEqual(beam["models"]["gas"]["bend_kms"],0.)
                self.assertAlmostEqual(beam["q_minus_full_shift_kms"],
                    beam["q_minus_full_kms"]-row["frames"]["relative"]["q_minus_full_kms"])

            slab_view = dict(beam_view,heights_kpc=[-.1,0.,.1],beam_cov_kpc2=[[.0004,0.],[0.,.0004]])
            volume = cutouts(*args[:4],dense.tolist(),*args[5:],view=slab_view)
            json.dumps(volume,allow_nan=False)
            from rar_zoom_pair_power import gravity_only, projection_support
            planned = cutouts(*args[:4],dense.tolist(),*args[5:],planned_view=slab_view)
            self.assertEqual(planned,gravity_only(volume))
            covered = projection_support(planned,dense)
            np.testing.assert_array_equal(covered,projection_support(volume,dense))
            self.assertLess(len(covered),len(dense))
            volume["octants"]["fine"]["slab"]["first_harmonic"]["covered_indices"] = []
            with self.assertRaisesRegex(ValueError,"coverage changed"):
                projection_support(volume,dense)
            gas = volume["native"]["midplane_gas"]
            self.assertEqual(gas["radii_kpc"],dense.tolist())
            self.assertEqual(len(gas["rings"]),len(dense))
            self.assertIsNone(output["native"]["midplane_gas"]["rings"][5]["vertical_flux_term_km2_s2"])
            self.assertIsNone(gas["rings"][0]["radial_stencil_separate"])
            self.assertFalse(gas["rings"][5]["radial_stencil_separate"])
            self.assertFalse(gas["rings"][5]["vertical_stencil_separate"])
            for g in gas["rings"]:
                self.assertAlmostEqual(g["mean_vphi_km_s"],0.)
                self.assertAlmostEqual(g["vertical_flux_term_km2_s2"],0.)
            for row in volume["octants"].values():
                slab = row["slab"]
                # At r=0.3 kpc the off-plane beam touches a ring sharing
                # the central cell in projection. No positive circular speed there.
                self.assertEqual(slab["native_streaming"],
                                 dict(status="nonpositive_native_ring",indices=[[0,1],[2,1]]))
                modes = row["beam"]["native_streaming"]
                self.assertEqual(modes["status"],"ok",modes)
                self.assertAlmostEqual(modes["projected"]["total"]["bend_kms"],
                                       row["beam"]["gas_minus_native_kms"])
                self.assertAlmostEqual(slab["models"]["gas"]["bend_kms"],0.)
                self.assertAlmostEqual(slab["thickness_shift_q_minus_full_kms"],
                                       slab["q_minus_full_kms"]-row["beam"]["q_minus_full_kms"])

            outer = dict(slab_view,indices=[5,7,9])
            resolved = cutouts(*args[:4],dense.tolist(),*args[5:],view=outer)
            for row in resolved["octants"].values():
                slab = row["slab"]
                modes = slab["native_streaming"]
                self.assertEqual(modes["status"],"ok",modes)
                self.assertAlmostEqual(modes["projected"]["total"]["bend_kms"],
                                       slab["gas_minus_native_kms"])

    def test_seventh_harmonic_alias_and_missing_force(self):
        from rar_zoom_beam import measure
        r = np.linspace(.5,4.,41)
        view = dict(indices=[10,20,30],inclination_deg=45.,beam_cov_kpc2=[[1.e-6,0.],[0.,1.e-6]])
        def project(n):
            phi = np.arange(n)*2*np.pi/n
            rho = np.ones((len(r),n))
            cells = np.zeros(rho.shape+(2,),int)
            los = rho*(70*np.cos(phi)+11*np.cos(7*phi))*np.sin(np.pi/4)
            g = rho*1.e-11
            g[20,1] = -1.e-11
            return measure(r,phi,view,rho,los,cells,dict(halo=g,native=g,qumond=g))["first_harmonic"]
        coarse = project(8)
        self.assertNotIn("all_angles",coarse)
        for n in (24,64):
            profile = project(n)
            for channel in ("point_kms","convolved_kms"):
                sparse = profile[channel]
                dense = profile["all_angles"][channel]
                self.assertAlmostEqual(sparse["gas"][20],81.)
                self.assertAlmostEqual(dense["gas"][20],70.)
                self.assertIsNotNone(sparse["halo"][20])
                self.assertIsNone(dense["halo"][20])
                self.assertIsNotNone(dense["halo"][21])

    def test_inclined_volume_against_direct_sum(self):
        from rar_zoom_beam import measure, slab_heights
        from rar_zoom_octants import velocity_bend
        r = np.linspace(.1,4.,79)
        phi = np.arange(64)*np.pi/32
        heights = np.array([-.2,-.05,0.,.05,.2])
        idx = [18,38,58]
        view = dict(indices=idx,inclination_deg=45.,beam_cov_kpc2=[[.0064,0.],[0.,.0064]])
        z,R,p = np.meshgrid(heights,r,phi,indexing="ij")
        rho = (1+2*z)*(1+.5*np.sin(p))
        los = z*100*np.sin(3*p)*np.exp(-((R-2.)/.25)**2)
        cells = np.zeros(los.shape+(2,),int)
        g = np.ones_like(los)*1e-11
        out = measure(r,phi,view,rho,los,cells,dict(native=g,halo=g,qumond=g),heights=heights)
        flux = rho*R*np.array([.075,.1,.05,.1,.075])[:,None,None]
        def direct(sign,first=False):
            values = []
            for radius in r[idx]:
                for angle in phi[::8]:
                    dx = R*np.cos(p)-radius*np.cos(angle)
                    dy = (R*np.sin(p)-radius*np.sin(angle)+sign*z)/np.sqrt(2.)
                    d2 = (dx**2+dy**2)/.0064
                    weights = flux*np.exp(-.5*d2)*(d2<=25.)
                    values.append(np.sum(los*weights)/weights.sum())
            if first:
                return np.reshape(values,(3,8))@np.cos(phi[::8])/(4*np.sin(np.pi/4))
            return velocity_bend(r[idx],np.reshape(values,(3,8)))["bend_kms"]
        profile = out["first_harmonic"]
        measured = profile["convolved_kms"]["gas"]
        self.assertIsNone(measured[0])
        np.testing.assert_allclose([measured[i] for i in idx],direct(-1,first=True),atol=1e-12)
        np.testing.assert_allclose(profile["point_kms"]["gas"],0.)
        self.assertAlmostEqual(out["models"]["gas"]["bend_kms"],direct(-1))
        self.assertGreater(abs(direct(-1)-direct(1)),.01)
        for bad in ([-.2,0.,.1],[0.],[-.1,0.,0.,.1],[-.1,.1]):
            with self.assertRaises(ValueError):
                slab_heights(bad)
        with self.assertRaises(ValueError):
            measure(r,phi,view,rho,los,cells,{},heights=2*heights)

    def test_beam_weighted_moments(self):
        from rar_zoom_beam import measure
        r = np.linspace(.1,4.,79)
        phi = np.arange(64)*np.pi/32
        view = dict(indices=[18,38,58],inclination_deg=45.,
                    beam_cov_kpc2=[[.01,.002],[.002,.012]])
        rho = np.ones((len(r),64))
        cells = np.zeros(rho.shape+(2,),int)
        g = 1.e-11/r[:,None]*rho
        v = np.exp(-((r[:,None]-2.)/.15)**2)*np.cos(4*phi)
        def run():
            return measure(r,phi,view,rho,v,cells,dict(native=g,halo=g,qumond=2*g))
        out = run()
        np.testing.assert_allclose(out["effective_leaves"],1.,atol=1.e-12)
        profile = out["first_harmonic"]
        np.testing.assert_allclose(profile["effective_leaves_by_covered_ring"],1.,atol=1.e-12)
        np.testing.assert_allclose(profile["point_kms"]["gas"],0.,atol=1.e-14)
        self.assertAlmostEqual(out["q_minus_full_kms"],0.)
        self.assertTrue(0.<out["gas_minus_native_kms"]<1.)
        v += 123.
        self.assertAlmostEqual(out["gas_minus_native_kms"],run()["gas_minus_native_kms"])
        rho[:] = 1.+.8*np.cos(3*phi)
        out = run()
        self.assertGreater(abs(out["q_minus_full_kms"]),1e-5)
        self.assertAlmostEqual(out["qumond_minus_gas_kms"],
            out["q_minus_full_kms"]+out["full_minus_native_kms"]-out["gas_minus_native_kms"])
        g[0,0] = -1.
        self.assertIsNotNone(run()["q_minus_full_kms"])
        g[18,0] = -1.
        broken = run()
        self.assertIsNone(broken["q_minus_full_kms"])
        speeds = broken["first_harmonic"]["convolved_kms"]
        self.assertIsNone(speeds["halo"][18])
        self.assertIsNotNone(speeds["gas"][18])
        self.assertIsNotNone(speeds["halo"][58])
        for cov in ([[1.,0.],[0.,1.]],[[.01,0.],[.01,.01]]):
            view["beam_cov_kpc2"] = cov
            with self.assertRaises(ValueError):
                run()

    def test_native_third_harmonic(self):
        from rar_zoom_beam import measure
        from ramses_snapshot_units import M_PER_KPC
        r = np.linspace(.1,4.,79)
        phi = np.arange(128)*np.pi/64
        view = dict(indices=[18,38,58],inclination_deg=45.,beam_cov_kpc2=[[.01,0.],[0.,.01]])
        h = np.array([-.1,0.,.1])
        z,R,p = np.meshgrid(h,r,phi,indexing="ij")
        rho = (1+.4*np.cos(p))*(1+z)
        cells = np.zeros(z.shape+(2,),int)
        vc = 32.+2*np.cos(3*p)
        g = vc**2*1e6/(R*M_PER_KPC)
        vr = -3*np.sin(3*p)+2*np.cos(p)
        vt = vc+(3+z)*np.cos(3*p)+2*np.sin(p)
        vz = 4*np.cos(4*p)
        los = (vr*np.sin(p)+vt*np.cos(p)+vz)/np.sqrt(2.)
        cylindrical = np.stack([vr,vt,vz],axis=-1)
        def run():
            return measure(r,phi,view,rho,los,cells,dict(native=g,halo=g,qumond=g),
                           heights=h,cylindrical=cylindrical)
        out = run()
        m = out["native_streaming"]
        self.assertAlmostEqual(m["midplane_knot_rms_kms"],3.)
        np.testing.assert_allclose(m["radial_real_imag_kms"],[[0,3]]*3,atol=1e-12)
        np.testing.assert_allclose(m["tangential_real_imag_kms"],[[3,0]]*3,atol=1e-12)
        self.assertAlmostEqual(m["projected"]["total"]["bend_kms"],out["gas_minus_native_kms"])
        expected = (3*np.cos(4*p)+z*np.cos(3*p)*np.cos(p))/np.sqrt(2.)
        check = measure(r,phi,view,rho,expected,cells,dict(native=g,halo=g,qumond=g),heights=h)
        np.testing.assert_allclose(m["projected"]["m3"]["alternating_kms"],
                                   check["models"]["gas"]["alternating_kms"],atol=1.e-12)
        g[1,58,8] = -1.
        self.assertEqual(run()["native_streaming"]["status"],"nonpositive_native_ring")
