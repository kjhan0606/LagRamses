import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import h5py
import numpy as np

from test_rar_zoom_force_convergence import write_snapshot
import rar_zoom_source as src


class ZoomSource(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.path = Path(tmp.name)/"source.h5"
        write_snapshot(self.path,3,1.)
        with h5py.File(self.path,"a") as h:
            h["header"].attrs.update(omega_m=.315,nlevelmax=4)
            # Refine the first base cell. The covered parent has sentinel density.
            h["amr/level_3/son_flag"][0] = 1
            h["hydro/level_3/uold_1"] = np.r_[999.,np.ones(511)]
            for d in (1,2,3):
                h[f"amr/level_4/xg_{d}"] = [1/16]
            h["amr/level_4/son_flag"] = np.zeros(8,dtype=int)
            h["hydro/level_4/uold_1"] = np.arange(1.,9.)
            h["particles/ptypep"] = [1,0,2,2,1]
            h["particles/mass"] = [.01,.2,.02,.02,.03]
            h["particles/mp0"] = np.full(5,1.)
            for d in (1,2,3):
                h[f"particles/x_{d}"] = [.99,.01,.1,.2,.5]
                h[f"sinks/xsink_{d}"] = [.1]
            h["sinks"].attrs["nsink"] = 1
            h["sinks/idsink"] = [3]
            h["sinks/msink"] = [.04]

    def test_restrict_prolong_wrap_and_sink(self):
        unit = src.physical_units(self.path,1.,.008,100.,.315).mass_msun
        with patch.object(src,"CHUNK",2):
            for level,n in ((3,8),(4,16),(5,32),(5,8)):
                b,c,meta = src.extract(self.path,[0.]*3,level,n)
                fraction = (n/2**level)**3
                mass = meta["mass_msun"]
                self.assertAlmostEqual(mass["gas"]/unit,fraction+3.5/512)
                self.assertAlmostEqual(mass["black_holes"]/unit,.04)
                self.assertAlmostEqual(mass["stars"]/unit,.04 if fraction==1 else .01)
                self.assertAlmostEqual(c.sum()/unit,.2)
                self.assertAlmostEqual(b.sum(),sum(mass[k] for k in ("gas","black_holes","stars")))
                self.assertEqual(meta["domain_sink_proxies_excluded"],2)
            report = src.forces(b,c,meta,[.3,.5,.7],[0,0,1],[1,0,0])
            json.dumps(report,allow_nan=False)

    def test_missing_sinks_and_cells(self):
        with h5py.File(self.path,"a") as h:
            del h["sinks"]
        with self.assertRaisesRegex(ValueError,"physical bodies"):
            src.extract(self.path,[.5]*3,3,8)
        with h5py.File(self.path,"a") as h:
            del h["amr/level_4"]
        with self.assertRaisesRegex(ValueError,"coverage"):
            src.extract(self.path,[.5]*3,3,8)

    def test_fourier_mode_absolute_units_and_cdm_exclusion(self):
        n = 32
        theta = 2*np.pi/n
        wave = np.cos(theta*np.arange(n))[:,None,None]
        mass = np.broadcast_to((2.+wave)*1.e7,(n,)*3)
        dx = .25
        meta = dict(mesh=n,cell_kpc=dx,center_grid=[16.]*3)
        def solve(dm):
            return src.forces(mass,dm,meta,[dx*4],[0,0,1],[1,0,0],4)["fields"]
        a,b = solve(mass*0.),solve(mass*2.)
        for key in ("baryon","qumond"):
            self.assertEqual(a[key],b[key])
        # Independent discrete eigenvalue and fourth-order gradient at x=20.
        G = 4.30091727003628e-6
        amp = 4*np.pi*G*1.e7/dx**2/(2-2*np.cos(theta))
        expected = amp*np.sin(20*theta)*(8*np.sin(theta)-np.sin(2*theta))/6
        measured = a["baryon"]["inward_m_s2"][0][0]*src.M_PER_KPC/1.e6
        self.assertAlmostEqual(measured/expected,1.,delta=5.e-5)
        np.testing.assert_allclose(b["halo"]["inward_m_s2"],3*np.array(a["baryon"]["inward_m_s2"]),atol=1.e-25)

    def test_native_sampling_and_aligned_refinement(self):
        from rar_zoom_cutout_compare import compare
        # Rounding at level 5 alone would move the cutout by one fine cell.
        args = (self.path, [.52]*3, 4, 8, [.2,.4,.6,.8,1.2], [0,0,1], [1,0,0])
        with self.assertRaisesRegex(ValueError, "No CDM"):
            compare(*args)
        with h5py.File(self.path,"a") as h:
            for d in (1,2,3):
                h[f"particles/x_{d}"][1] = .53
        out = compare(*args)
        json.dumps(out, allow_nan=False)
        raised = compare(*args, force_heights=[-.4,-.2,0.,.2,.4])
        json.dumps(raised,allow_nan=False)
        self.assertEqual(out["native"],{k:v for k,v in raised["native"].items() if k!="off_plane"})
        off = raised["native"]["off_plane"]
        self.assertEqual(off["positive_heights_kpc"],[.2,.4])
        self.assertFalse(np.any(raised["polar_gap"]["same_sign_and_separate_leaves"]))
        self.assertTrue(all(not ring["separate_planes_and_center"] for row in off["support"] for ring in row))
        gap = raised["polar_gap"]
        self.assertEqual(set(gap["potential_shape"]),{"qumond","halo"})
        self.assertEqual(len(gap["potential_shape"]["halo"]),5)
        self.assertEqual(np.shape(gap["same_nonzero_sign"]),(2,5))
        for key, case in raised["cases"].items():
            self.assertEqual(case["fields"],out["cases"][key]["fields"])
            f = case["polar_excess"]["fields"]
            np.testing.assert_allclose(gap["q_minus_native_m_s2"][key],
                np.array(gap["q_minus_halo_m_s2"][key])+gap["halo_minus_native_m_s2"][key],
                atol=1.e-24,rtol=1.e-12)
            np.testing.assert_allclose(gap["q_minus_halo_m_s2"][key],
                np.array(f["qumond"]["polar_mean_m_s2"])-f["halo"]["polar_mean_m_s2"],atol=0)
        cases = out["cases"]
        self.assertEqual(cases["fine"]["source"]["start"], [8]*3)
        self.assertGreater(cases["base"]["source"]["mass_msun"]["cdm"], 0.)
        self.assertGreater(cases["wide"]["source"]["mass_msun"]["cdm"], 0.)
        parent = out["native"]
        from rar_zoom_equal_gbar import native_leaf_sets
        stored = json.loads(json.dumps(parent))
        rings = native_leaf_sets(stored,cases["base"]["radii_kpc"],cases["base"]["azimuths_rad"])
        self.assertIn(0,rings[0])
        self.assertEqual(list(map(len,rings)),parent["distinct_leaves"])
        seconds = src.physical_units(self.path,1.,.008,100.,.315).time_seconds
        # +x ray at 1.2 kpc crosses one native cell from the centre.
        self.assertAlmostEqual(parent["inward_m_s2"][-1][0]*seconds**2/src.M_PER_KPC, 1.)
        self.assertGreater(parent["center_hits"][0], 0)
        self.assertFalse(out["bends"][0]["disjoint_native_rings_and_center"])
        self.assertEqual(len(out["bends"]), 4)
        delta = np.asarray(cases["fine"]["fields"]["halo"]["inward_m_s2"])-parent["inward_m_s2"]
        np.testing.assert_allclose(cases["fine"]["halo_minus_native_m_s2"]["peak_abs"],
                                   abs(delta).max(axis=1), atol=0)

    def test_mirror_support_cross_angle_and_level(self):
        from rar_zoom_cutout_compare import mirror_support
        cells = np.array([[[[3,1],[3,2]]],[[[3,3],[3,4]]],[[[3,2],[3,1]]]])
        def check(center=(3,0)):
            return mirror_support(cells,center,8.)[0][0]
        self.assertEqual(check()["shared_face_leaves"],2)
        self.assertEqual(check()["same_leaf_azimuths"],0)
        self.assertFalse(check()["separate_planes_and_center"])
        cells[2,:,:,0] = 4
        self.assertTrue(check()["separate_planes_and_center"])
        self.assertFalse(check((4,1))["separate_planes_and_center"])
        cells[2,0,0] = [3,3]
        self.assertEqual(check()["shared_midplane_leaves"],1)
        self.assertFalse(check()["separate_planes_and_center"])

    def test_native_harmonic_mirror(self):
        from rar_zoom_cutout_compare import native
        # Ring at one cell from a leaf centre, height two cells. A spherical
        # harmonic field gives zero polar component on these exact cell centres.
        meta = dict(snapshot=str(self.path),center_box=[.5625]*3,physical_box_kpc=8.,
                    time_seconds=np.sqrt(src.M_PER_KPC))
        report = dict(source=meta,radii_kpc=[1.,2.,3.],azimuths_rad=(np.arange(4)*np.pi/2).tolist(),
                      major=[1.,0.,0.],disc_normal=[0.,0.,1.])
        off = native(report,heights=[-2.,0.,2.])["off_plane"]
        self.assertTrue(off["support"][0][0]["separate_planes_and_center"])
        np.testing.assert_allclose(off["total_polar_mean_m_s2"],0.,atol=1.e-14)
        with h5py.File(self.path,"a") as h:
            h["gravity/level_3/f_3"][:] *= 2
        off = native(report,heights=[-2.,0.,2.])["off_plane"]
        r = np.array(report["radii_kpc"])
        np.testing.assert_allclose(off["total_polar_mean_m_s2"][0],2*r/np.hypot(r,2.),atol=1.e-14)

    def test_spherical_null_and_kuzmin_polar_force(self):
        h = np.array([-.7,-.2,0.,.2,.7])
        r = np.array([.5,1.,3.])
        z = h[:,None,None]
        R = r[None,:,None]
        t = R**2+(abs(z)+1)**2
        boost = np.sqrt(.25+t)-.5
        spherical = (1+R**2+z**2)**(-1.5)
        def field(component, offset):
            baryon = (component+offset)/t**1.5
            return dict(baryon=baryon,qumond=baryon*(1+boost),halo=baryon+component*spherical)
        er,ez = field(R,0),field(z,np.sign(z))
        # Uniform normal acceleration cancels between the two faces.
        ez["halo"] += .3
        out = src.polar_excess(r,h,er,ez)["fields"]
        self.assertLess(out["halo"]["spherical"]["all_components"]["min_component_error_m_s2"],1.e-14)
        self.assertLess(out["qumond"]["spherical"]["midplane"]["min_component_error_m_s2"],1.e-14)
        self.assertGreater(out["qumond"]["spherical"]["with_vertical"]["min_component_error_m_s2"],.01)
        np.testing.assert_allclose(out["halo"]["polar_mean_m_s2"],0.,atol=2.e-16)
        expected = boost*R/(t**1.5*np.hypot(R,z))
        np.testing.assert_allclose(out["qumond"]["polar_mean_m_s2"],expected[3:,:,0],atol=0.)
        with self.assertRaisesRegex(ValueError,"symmetric"):
            src.polar_excess(r,[-.4,0.,.2],er,ez)

        from rar_zoom_cutout_compare import shape_control
        for model in ("qumond","halo"):
            rows = shape_control(r,h[3:],{"base":out[model]})
            for row in rows:
                fit = row["by_reconstruction"]["base"]
                if model == "halo":
                    np.testing.assert_allclose(fit["q_by_height"],1.)
                    self.assertLess(fit["min_peak_error_m_s2"],1.e-15)
                else:
                    np.testing.assert_allclose(fit["q_by_height"],np.sqrt(h[3:]/(h[3:]+1)))
                    self.assertGreater(fit["min_peak_error_m_s2"],0.)

    def test_variable_flattening_order(self):
        from rar_zoom_cutout_compare import nesting_control
        r = np.array([1.,2.])
        z = np.array([.25,1.])
        def field(q2):
            return dict(radial_mean_m_s2=np.broadcast_to(r,(2,2)),
                        restoring_mean_m_s2=z[:,None]/np.broadcast_to(q2,(2,2)))
        kuzmin = field((z/(1+z))[:,None])
        t = r**2+(1+z[:,None])**2
        for key in kuzmin:
            kuzmin[key] = kuzmin[key]*(np.sqrt(.25+t)-.5)/t**1.5
        result = nesting_control(r,z,dict(base=kuzmin))
        inner,outer = result["crossing_pair"]
        np.testing.assert_allclose(inner["equatorial_squared_kpc2"],3.)
        np.testing.assert_allclose(inner["polar_squared_kpc2"],1.5)
        np.testing.assert_allclose(outer["equatorial_squared_kpc2"],69/16)
        np.testing.assert_allclose(outer["polar_squared_kpc2"],69/80)
        def varying(amplitude):
            return {sign:{key:values*(1+sign*amplitude) for key,values in kuzmin.items()}
                    for sign in (-1,1)}
        inner,outer = nesting_control(r,z,varying(.2))["crossing_pair"]
        np.testing.assert_allclose(inner["equatorial_squared_kpc2"][1],4.)
        np.testing.assert_allclose(outer["equatorial_squared_kpc2"][0],101/24)
        np.testing.assert_allclose(inner["polar_squared_kpc2"][0],4/3)
        np.testing.assert_allclose(outer["polar_squared_kpc2"][1],101/80)
        self.assertIsNone(nesting_control(r,z,varying(.25))["crossing_pair"])
        # C^2=A^2/(1+A^2/4) increases with A, despite the changing shape.
        variable = field((1-z[:,None]**2/4)/(1+r**2/4))
        for cases in (dict(base=field(.5)),dict(base=variable),dict(base=kuzmin,wide=field(1.))):
            self.assertIsNone(nesting_control(r,z,cases)["crossing_pair"])
        kuzmin["restoring_mean_m_s2"][1,0]=0.
        result = nesting_control(r,z,dict(base=kuzmin))
        self.assertEqual(result["excluded_points"],1)
        self.assertIsNone(result["crossing_pair"])

    def test_nesting_sweep_matches_pair_search(self):
        from rar_zoom_cutout_compare import nesting_control
        rng = np.random.default_rng(435)
        r,z = np.meshgrid([1.,2.,3.,4.],[.1,.3,.8])
        for width in (0.,.1,1.,3.):
            for _ in range(10):
                er,ez = np.exp(rng.normal(size=(2,*r.shape)))
                frames = {i:dict(radial_mean_m_s2=er*np.exp(i*width),
                                 restoring_mean_m_s2=ez*np.exp(-i*width)) for i in (-1,1)}
                got = nesting_control(r[0],z[:,0],frames)["crossing_pair"]
                q2 = z*er/(r*ez)
                a,b = q2*np.exp(-2*width),q2*np.exp(2*width)
                low,high = (r*r+z*z/b).ravel(),(r*r+z*z/a).ravel()
                bottom,top = (z*z+r*r*a).ravel(),(z*z+r*r*b).ravel()
                cross = (high[:,None]<low)&(bottom[:,None]>top)
                self.assertEqual(got is not None,bool(cross.any()))

    def test_shape_minimax_and_box(self):
        from rar_zoom_cutout_compare import shape_control
        z = np.array([.5,1.,2.])
        def field(u,v):
            return dict(radial_mean_m_s2=(np.hypot(1,z)*u/z)[:,None],
                        restoring_mean_m_s2=(np.hypot(1,z)*v)[:,None])
        def fit(**fields):
            return shape_control([1.],z,fields)[0]
        # A flattened potential has nonzero polar force and constant q.
        flat = field(np.array([1.,2.,3.]),np.array([4.,8.,12.]))
        f = fit(base=flat)["by_reconstruction"]["base"]
        np.testing.assert_allclose(f["q_by_height"],.5)
        self.assertLess(f["min_peak_error_m_s2"],1.e-14)
        base = field([1.,2.,3.],[1.,6.,6.])
        alt = field([1.,2.,3.],[2.,5.,6.])
        row = fit(base=base,wide=alt)
        # The active pair changes from heights 1,2 to heights 2,3 in the box.
        self.assertAlmostEqual(row["by_reconstruction"]["base"]["min_peak_error_m_s2"],4/3)
        box = row["independent_component_envelope"]
        self.assertAlmostEqual(box["min_peak_error_m_s2"],.6)
        np.testing.assert_allclose(box["inverse_q_squared_range"],[2.2]*2)
        overlap = fit(base=base,wide=field([1.,2.,3.],[3.,2.,6.]))
        self.assertAlmostEqual(overlap["independent_component_envelope"]["min_peak_error_m_s2"],0.)
        bad = fit(base=base,wide=field([0.,2.,3.],[1.,6.,6.]))
        self.assertIsNone(bad["independent_component_envelope"])
        self.assertIsNone(bad["by_reconstruction"]["wide"])

    def test_shape_against_linear_program(self):
        from scipy.optimize import linprog
        from rar_zoom_cutout_compare import shape_control
        rng = np.random.default_rng(153)
        heights = np.arange(1.,7.)
        for _ in range(12):
            x,y = rng.uniform(.2,4.,(2,3,6))
            fields = {i:dict(radial_mean_m_s2=(np.hypot(1,heights)*a/heights)[:,None],
                             restoring_mean_m_s2=(np.hypot(1,heights)*b)[:,None])
                      for i,(a,b) in enumerate(zip(x,y))}
            fit = shape_control([1.],heights,fields)[0]["independent_component_envelope"]
            lhs = np.column_stack([np.r_[x.min(axis=0),-x.max(axis=0)],-np.ones(12)])
            rhs = np.r_[y.max(axis=0),-y.min(axis=0)]
            lp = linprog([0,1],A_ub=lhs,b_ub=rhs,bounds=(0,None))
            self.assertTrue(lp.success)
            self.assertAlmostEqual(lp.fun,fit["min_peak_error_m_s2"],places=10)
            for alpha in fit["inverse_q_squared_range"]:
                self.assertTrue(np.all(lhs@[alpha,lp.fun] <= rhs+1.e-10))

    def test_vertical_projection_on_rotated_disc(self):
        n = 32
        mass = np.broadcast_to((2.+np.cos(2*np.pi*np.arange(n)/n))[:,None,None]*1.e7,(n,)*3)
        meta = dict(mesh=n,cell_kpc=.25,center_grid=[16.]*3)
        out = src.forces(mass,mass,meta,[1.],[1,0,0],[0,1,0],8,heights=[-1.,0.,1.])
        radial = src.forces(mass,mass,meta,[1.],[0,0,1],[1,0,0],8)
        ref = radial["fields"]["baryon"]["inward_m_s2"][0][0]
        self.assertLess(ref,0)
        halo = out["polar_excess"]["fields"]["halo"]
        np.testing.assert_allclose(halo["restoring_mean_m_s2"],ref,atol=0.)
        np.testing.assert_allclose(halo["polar_mean_m_s2"],ref/np.sqrt(2.),atol=0.)

    def test_paired_features_from_native_cutout(self):
        from rar_zoom_cutout_compare import compare
        from rar_zoom_equal_gbar import paired_features
        with h5py.File(self.path, "a") as h:
            for d in (1,2,3):
                h[f"particles/x_{d}"][1] = .53
        report = compare(self.path, [.52]*3, 4, 8, [.2,.4,.6,.8,1.,1.2], [0,0,1], [1,0,0])
        result = paired_features(json.loads(json.dumps(report, allow_nan=False)), 10.)
        self.assertEqual(result["counts"]["candidates"], 1)
        self.assertEqual(result["counts"]["matched"], 1)
        self.assertFalse(result["pairs"][0]["native_support_certified"])

    def test_wide_fine_frozen_selection(self):
        from rar_zoom_cutout_compare import compare
        from rar_zoom_equal_gbar import paired_features
        with h5py.File(self.path, "a") as h:
            for d in (1,2,3):
                h[f"particles/x_{d}"][1] = .53
        args = (self.path,[.52]*3,4,8,[.2,.4,.6,.8,1.,1.2],[0,0,1],[1,0,0])
        original = compare(*args)
        report = compare(*args,wide_fine=True)
        self.assertEqual({k:v for k,v in report.items() if k!="wide_fine"},original)
        split = compare(*args,wide_fine=True,field_split=True)
        pairs = paired_features(split,10.)
        detail = pairs["pairs"][0].pop("field_split")
        self.assertEqual(pairs,paired_features(report,10.))
        self.assertEqual(detail["control"],"halo")
        self.assertEqual(len(detail["cases"]),4)
        for key,case in detail["cases"].items():
            expected = pairs["pairs"][0]["wide_fine"]["balanced"]["qumond_minus_halo_dex"][key]
            self.assertAlmostEqual(sum(case["terms_dex"].values()),expected)
        split["cases"]["fine"]["field_split"]["median_m_s2"]["local_vector"][0] = -1.
        checked = paired_features(split,10.)
        self.assertEqual(checked["pairs"][0].pop("field_split")["cases"]["fine"]["unsupported"],["local_vector"])
        self.assertEqual(checked,pairs)
        def projected():
            result = paired_features(report,10.)
            json.dumps(result,allow_nan=False)
            return result["pairs"][0].pop("wide_fine")
        trial = projected()
        self.assertTrue(trial["matches"])
        b = trial["balanced"]
        g = b["qumond_minus_halo_dex"]
        self.assertAlmostEqual(b["interaction_dex"],g["base"]+g["wide_fine"]-g["fine"]-g["wide"])
        extra = report["wide_fine"]
        extra["fields"]["baryon"]["median_m_s2"][1] *= 1.e20
        self.assertFalse(projected()["matches"])
        extra["fields"]["halo"]["median_m_s2"][3] = 0.
        self.assertIsNone(projected()["balanced"])
        result = paired_features(report,10.)
        del result["pairs"][0]["wide_fine"]
        self.assertEqual(result,paired_features(original,10.))
        extra["source"]["start"][0] += 1
        with self.assertRaisesRegex(ValueError,"Unaligned"):
            projected()

    def test_bend_sign_and_nonpositive_mask(self):
        from rar_zoom_cutout_compare import bends
        r = [1.,2.,4.]
        def profile(middle):
            return dict(median_m_s2=[1.,middle,16.])
        parent = dict(profile(4), center_hits=[0]*3, support=[dict(radii_kpc=r,disjoint_rings=True)])
        cases = {k:dict(fields=dict(qumond=profile(m),halo=profile(4)))
                 for k,m in zip(("base","wide","fine"),(8,16,2))}
        def read():
            return next(bends(r,parent,cases))
        self.assertAlmostEqual(read()["larger_box_shift_dex"],np.log10(2))
        self.assertAlmostEqual(read()["finer_pitch_shift_dex"],-np.log10(4))
        self.assertFalse(read()["same_nonzero_gap_sign"])
        cases["fine"]["fields"]["qumond"] = profile(8)
        self.assertTrue(read()["same_nonzero_gap_sign"])
        parent.update(profile(10))
        self.assertFalse(read()["same_nonzero_gap_sign"])
        parent.update(profile(0))
        self.assertIsNone(read()["same_nonzero_gap_sign"])

    def wave_snapshot(self, pic=False):
        path = self.path.with_name("data_00001.h5")
        self.path.rename(path)
        with h5py.File(path,"a") as h:
            h["header"].attrs.update(time=.01,nstep_coarse=3)
            if not pic:
                del h["particles"]
                del h["sinks"]
            h["gravity/level_3/psi_re"] = np.r_[999.,np.full(511,2.)]
            h["gravity/level_3/psi_im"] = np.full(512,7.)
            h["gravity/level_4/psi_re"] = np.full(8,-3.)
            h["gravity/level_4/psi_im"] = np.full(8,4.)
        sidecar = path.with_name("dm_run_provenance_00001.txt")
        sidecar.write_text(f"""# dm_run_provenance_v1
dark_matter_model = fdm
fdm_enabled = T
sidm_enabled = F
pic_enabled = {"T" if pic else "F"}
fdm_force_accounting = resolved_wave_only
fdm_use_hjm = T
fdm_first_wave_level = 4
m_axion_ev = 1.0E-22
aexp = 1
time_code = 0.01
nstep_coarse = 3
""")
        return path,sidecar

    def test_wave_and_hjm_density(self):
        path,sidecar = self.wave_snapshot()
        unit = src.physical_units(path,1.,.008,100.,.315).mass_msun
        for level in (3,4,5):
            b,d,meta = src.extract(path,[.5]*3,level,2**level,fdm=True)
            self.assertAlmostEqual(d.sum()/unit,(511*2+25)/512)
            self.assertAlmostEqual(b.sum()/unit,(511+4.5)/512)
            self.assertEqual(meta["mass_msun"]["cdm"],0.)
            self.assertEqual(meta["wave"]["first_wave_level"],4)
        sidecar.write_text(sidecar.read_text().replace("fdm_use_hjm = T","fdm_use_hjm = F"))
        _,d,_ = src.extract(path,[.5]*3,3,8,fdm=True)
        self.assertAlmostEqual(d.sum()/unit,(511*53+25)/512)
        sidecar.write_text(sidecar.read_text().replace("nstep_coarse = 3","nstep_coarse = 2"))
        with self.assertRaisesRegex(ValueError,"epoch"):
            src.extract(path,[.5]*3,3,8,fdm=True)

    def test_wave_source_separation(self):
        path,_ = self.wave_snapshot(pic=True)
        with self.assertRaisesRegex(ValueError,"explicit FDM"):
            src.extract(path,[.5]*3,3,8)
        with self.assertRaisesRegex(ValueError,"Mixed FDM"):
            src.extract(path,[.5]*3,3,8,fdm=True)
        with h5py.File(path,"a") as h:
            h["particles/ptypep"][1] = 1
        b,d,meta = src.extract(path,[0.]*3,4,16,fdm=True)
        def fields(dark):
            result = src.forces(b,dark,meta,[1.,2.],[0,0,1],[1,0,0],8)
            json.dumps(result,allow_nan=False)
            return result["fields"]
        zero,one,two = fields(d*0),fields(d),fields(d*2)
        self.assertEqual(set(one),{"baryon","fdm","qumond"})
        for name in ("baryon","qumond"):
            self.assertEqual(zero[name],two[name])
        a,c,e = (np.asarray(f["fdm"]["inward_m_s2"]) for f in (zero,one,two))
        np.testing.assert_allclose(a,one["baryon"]["inward_m_s2"],atol=1.e-25)
        np.testing.assert_allclose(e-a,2*(c-a),atol=1.e-25)
        self.assertGreater(np.linalg.norm(c-a),0.)
        g = one["fdm"]["median_m_s2"][0]
        self.assertAlmostEqual(one["fdm"]["circular_kms"][0]**2,g*src.M_PER_KPC/1e6)
        self.assertIsNotNone(one["fdm"]["rar_residual_dex"][0])


    def test_fdm_aligned_bends(self):
        from rar_zoom_fdm_bends import compare
        path,_ = self.wave_snapshot()
        report = compare(path,[.0625]*3,4,8,[.2,.4,.6,.8,1.,1.2],[0,0,1],[1,0,0],10.)
        split = compare(path,[.0625]*3,4,8,[.2,.4,.6,.8,1.,1.2],[0,0,1],[1,0,0],10.,field_split=True)
        detail = split["pairs"][0].pop("field_split")
        self.assertEqual(detail["control"],"fdm")
        for key,case in detail["cases"].items():
            expected = report["pairs"][0]["balanced"]["qumond_minus_fdm_dex"][key]
            self.assertAlmostEqual(sum(case["terms_dex"].values()),expected)
        self.assertEqual(split["pairs"],report["pairs"])
        json.dumps(report,allow_nan=False)
        self.assertEqual(report["counts"]["matched"],1)
        self.assertIsNotNone(report["pairs"][0]["balanced"])
        cases = report["cases"]
        self.assertEqual([c["source"]["mesh"] for c in cases.values()],[8,16,16,32])
        for key in ("base","wide"):
            for family in ("gas","fdm"):
                def mass(name):
                    return cases[name]["source"]["mass_msun"][family]
                self.assertAlmostEqual(mass(key)/mass("fine" if key=="base" else "wide_fine"),1.)

    def test_fdm_balanced_interaction(self):
        from rar_zoom_fdm_bends import paired, CASES
        radii = np.array([1.,2.,3.,5.,6.,10.])
        cases = {}
        for key,shift in zip(CASES,[.1,.2,.3,-.1]):
            baseline = np.log10(radii)**2
            model = baseline.copy()
            model[4] += shift
            fields = {name:dict(median_m_s2=v.tolist()) for name,v in
                      (("baryon",np.ones(6)),("qumond",10**model),("fdm",10**baseline))}
            cases[key] = dict(fields=fields)
        def run():
            return paired(radii,cases,.01)
        row = run()["pairs"][0]["balanced"]
        w = row["weights"][4]
        self.assertAlmostEqual(row["bends_dex"]["base"]["fdm"],0.)
        self.assertAlmostEqual(row["box_shift_dex"],.1*w)
        self.assertAlmostEqual(row["mesh_shift_dex"],.2*w)
        self.assertAlmostEqual(row["interaction_dex"],-.5*w)
        np.testing.assert_allclose(row["interaction_by_ring_dex"],[0,0,0,0,-.5*w,0],atol=1.e-14)
        self.assertAlmostEqual(row["interaction_abs_sum_dex"],.5*w)
        self.assertFalse(row["same_nonzero_sign"])
        fields["qumond"]["median_m_s2"] = (10**(baseline+.2)).tolist()
        self.assertIsNone(run()["pairs"][0]["balanced"]["same_nonzero_sign"])
        fields["fdm"]["median_m_s2"][0] = -1.
        self.assertIsNone(run()["pairs"][0]["balanced"])
        fields["baryon"]["median_m_s2"][1] = 2.
        self.assertEqual(run()["counts"]["outside_tolerance"],1)

    def test_joint_resolution_audit(self):
        from rar_zoom_cutout_compare import compare, resolution_audit
        reader = self.path.parent
        (reader/"effective.nml").write_text("omega_m=.315\nomega_b=.063\nboxlen=1\nhydro=.true.\nlevelmin=1\nlevelmax=2\n")
        (reader/"reader_density_check.json").write_text(json.dumps(dict(levels=[
            dict(level=1,leaves=7),dict(level=2,leaves=8)])))
        with h5py.File(self.path,"a") as h:
            del h["particles"]
            h["particles/ptypep"] = np.zeros(15,dtype=int)
            h["particles/mass"] = np.r_[np.full(7,.1),np.full(8,.0125)]
            # Coarse particles outside the innermost two apertures.
            h["particles/x_1"] = .5 + np.r_[np.full(7,.75),np.full(8,.125)]/8
            for d in (2,3):
                h[f"particles/x_{d}"] = np.full(15,.5)
        args = (self.path,[.5]*3,4,8,[.2,.4,.8,1.],[0,0,1],[1,0,0])
        with self.assertRaisesRegex(ValueError,"together"):
            compare(*args,ic_reader=reader)
        with self.assertRaisesRegex(ValueError,"epoch"):
            compare(*args,ic_reader=reader,r200c_kpc=1.,aexp=.5)
        out = compare(*args,ic_reader=reader,r200c_kpc=1.,aexp=1.)
        json.dumps(out,allow_nan=False)
        audit = out["resolution_audit"]
        census = audit["census"]
        self.assertFalse(census["finest_cdm_target_met_inside_r200c"])
        self.assertEqual(census["apertures"][0]["finest_cdm_count"],8)
        self.assertEqual([r["coarser_cdm_count"] for r in audit["rings"]],[0,0,7,7])
        self.assertGreater(out["cases"]["fine"]["coarse_cdm"]["max_abs_inward_m_s2"][0],0.)
        kwargs = dict(ic_reader=reader,r200c_kpc=1.,aexp=1.,half_height=.3)
        with self.assertRaisesRegex(ValueError,"own disc annulus"):
            compare(*args,annulus_edges=[0.,.3,.6,.7,1.1],**kwargs)
        local = compare(*args,annulus_edges=[0.,.3,.6,.9,1.1],**kwargs)
        disc = local["resolution_audit"]["census"]["disc_annuli"]
        self.assertEqual([r["coarser_cdm_count"] for r in disc["rings"]],[0,0,7,0])
        self.assertEqual(local["cases"],out["cases"])
        plain = compare(*args)
        self.assertNotIn("resolution_audit",plain)
        for key,case in out["cases"].items():
            self.assertEqual(case["fields"],plain["cases"][key]["fields"])
            for i,row in enumerate(audit["rings"]):
                full = case["fields"]["halo"]["median_m_s2"][i]
                retained = case["coarse_cdm"]["baryons_plus_finest_cdm"]["median_m_s2"][i]
                change = row["full_minus_retained_log_force_dex"][key]
                if min(full,retained)>0:
                    self.assertAlmostEqual(change,np.log10(full)-np.log10(retained))
                else:
                    self.assertIsNone(change)
                self.assertEqual(row["positive_baryon_force"][key],
                                 case["fields"]["baryon"]["median_m_s2"][i]>0)
        census["center_box"][0] = .3
        with self.assertRaisesRegex(ValueError,"metadata"):
            resolution_audit(out["cases"],census)

    def test_mass_selected_field(self):
        reader = self.path.parent
        (reader/"effective.nml").write_text("omega_m=.315\nomega_b=.063\nboxlen=1\nhydro=.true.\nlevelmin=1\nlevelmax=2\n")
        (reader/"reader_density_check.json").write_text(json.dumps(dict(levels=[
            dict(level=1,leaves=7),dict(level=2,leaves=8)])))
        with h5py.File(self.path,"a") as h:
            del h["particles"]
            h["particles/ptypep"] = np.zeros(15,dtype=int)
            h["particles/mass"] = np.r_[np.full(7,.1),np.full(8,.0125)]
            xyz = np.random.default_rng(434).uniform(.2,.8,(15,3))
            for i in range(3):
                h[f"particles/x_{i+1}"] = xyz[:,i]
        with patch.object(src,"CHUNK",3):
            b,d,meta,low = src.extract(self.path,[.5]*3,4,16,ic_reader=reader)
        self.assertEqual(meta["cdm_initial_classes"]["domain_counts"],[7,8])
        self.assertAlmostEqual(low.sum()/d.sum(),.875)
        args = meta,[.5,1.,2.],[0,0,1],[1,0,0]
        report = src.forces(b,d,*args,heights=(-.5,0.,.5),coarse=low)
        full = src.forces(b,d,*args,heights=(-.5,0.,.5))
        fine = src.forces(b,d-low,*args)
        self.assertEqual(report["fields"],full["fields"])
        self.assertEqual(report["polar_excess"],full["polar_excess"])
        audit = report["coarse_cdm"]
        np.testing.assert_allclose(audit["baryons_plus_finest_cdm"]["inward_m_s2"],
                                   fine["fields"]["halo"]["inward_m_s2"],rtol=1.e-10,atol=1.e-26)
        self.assertGreater(np.max(audit["max_abs_inward_m_s2"]),0.)
        json.dumps(report,allow_nan=False)
        with h5py.File(self.path,"a") as h:
            h["particles/mass"][0] = .0125
        with self.assertRaisesRegex(ValueError,"census"):
            src.extract(self.path,[.5]*3,4,16,ic_reader=reader)
        with h5py.File(self.path,"a") as h:
            h["particles/mass"][0] = .05
        with self.assertRaisesRegex(ValueError,"spectrum"):
            src.extract(self.path,[.5]*3,4,16,ic_reader=reader)

    def test_external_coarse_tide(self):
        n = 32
        meta = dict(mesh=n,cell_kpc=.25,center_grid=[16.]*3)
        baryons = np.zeros((n,)*3)
        baryons[16,16,16] = 1.e9
        coarse = np.zeros_like(baryons)
        coarse[24,16,16] = 1.e8  # 2 kpc away, outside both rings.
        args = meta,[.5,1.],[0,0,1],[1,0,0]
        result = src.forces(baryons,coarse,*args,coarse=coarse)
        audit = result["coarse_cdm"]
        tide = np.asarray(audit["inward_m_s2"])
        self.assertTrue(np.all(tide[:,0]<0))
        self.assertTrue(np.all(tide[:,16]>0))
        full = np.asarray(result["fields"]["halo"]["median_m_s2"])
        base = np.asarray(result["fields"]["baryon"]["median_m_s2"])
        np.testing.assert_allclose(audit["full_minus_retained_dex"],np.log10(full/base),atol=1.e-14)
        np.testing.assert_allclose(audit["full_minus_retained_kms"],
            (np.sqrt(full)-np.sqrt(base))*np.sqrt(np.array(args[1])*src.M_PER_KPC)/1000,atol=1.e-12)
        with self.assertRaisesRegex(ValueError,"subset"):
            src.forces(baryons,coarse,*args,coarse=2*coarse)
