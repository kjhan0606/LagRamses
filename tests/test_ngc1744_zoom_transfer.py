"""Synthetic AMR and aperture tests without access to observed velocities."""
import json
import tempfile
from pathlib import Path
import unittest
from unittest.mock import patch

import h5py
import numpy as np

from test_rar_zoom_force_convergence import write_snapshot
import ngc1744_zoom_transfer as zoom


class Transfer(unittest.TestCase):
    def test_harmonic_rotator_and_vertical_flow(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/"disc.h5"
            write_snapshot(path,5,1.)
            center = np.full(3,.5+.5/32)
            with h5py.File(path,"a") as h:
                h["header"].attrs.update(gamma=5/3,boxlen_ini=.032)
                group = h.create_group("hydro/level_5")
                x,y = [.5-h[f"gravity/level_5/f_{j}"][:]-center[j-1] for j in (1,2)]
                motion = np.stack([1.-y,2.+x,np.full_like(x,4.)])
                for j,v in enumerate([np.ones_like(x),*motion,1.+.5*(motion**2).sum(0)],1):
                    group[f"uold_{j}"] = v
            xy = np.array([[2.,0.],[-2.,0.],[0.,3.],[0.,0.]])/zoom.KPC_PER_ARCSEC
            for side in (-1,1):
                parts = {}
                fields, info = zoom.sample(path,xy,center,[0,0,1],[1,0,0],side,[3.2,6.4,9.6],
                                           components=parts)
                np.testing.assert_allclose(parts["vertical"][:3],side*3.2*np.cos(zoom.INC))
                for key in ("radial","azimuthal_excess"):
                    np.testing.assert_allclose(parts[key][:3],0.,atol=1.e-12)
                self.assertTrue(all(np.isnan(v[-1]) for v in parts.values()))
                projected = np.array([.2,-.2,0.])*np.sin(zoom.INC)
                np.testing.assert_allclose(fields["circular"][:3],projected,atol=1.e-13)
                self.assertTrue(np.isnan(fields["circular"][3]))
                np.testing.assert_allclose(fields["gas"],np.r_[projected,0.]+side*3.2*np.cos(zoom.INC))
                self.assertEqual(info["center_leaf_samples"],1)

    def test_full_apertures_missing_flux_and_symmetric_limit(self):
        targets = zoom.apertures().reshape(-1,2)
        points = np.repeat(targets,2,axis=0)
        flux = np.tile([1.,3.],len(targets))
        def mock_sample(path,xy,**kwargs):
            cold = xy[:,0]*.4
            gas = cold.copy()
            gas[:len(points)] += np.tile([3.,-1.],len(targets))
            cold[0] = np.nan
            return dict(circular=cold,gas=gas,vertical_los=np.zeros_like(gas)),{}
        with patch.object(zoom,"sample",mock_sample):
            result = zoom.diagnostic(Path("mock"),points,flux,np.eye(2)*.0001)
        json.dumps(result,allow_nan=False)
        self.assertEqual(result["sampling"]["circular_missing_apertures"],1)
        self.assertAlmostEqual(result["sampling"]["circular_max_unsupported_light_fraction"],.25)
        self.assertIsNone(result["triplets"][0]["los_sum_kms"]["gas_minus_circular_beam"])
        for row in result["triplets"]:
            for key in ("los_sum_kms","false_accel_m_s2","centered_accel_m_s2"):
                self.assertAlmostEqual(row[key]["gas_beam"],0.)
                self.assertAlmostEqual(row[key]["gas_beam_shift"],0.)
        self.assertAlmostEqual(result["triplets"][-1]["los_sum_kms"]["gas_minus_circular_beam"],0.)

    def test_motion_closure_and_common_vertical_offset(self):
        points = zoom.apertures().reshape(-1,2)
        def sample(path,xy,components,**kwargs):
            x,y = xy.T
            cold = .5*x
            components.update(radial=.02*x*y,vertical=np.full_like(x,7.),
                              azimuthal_excess=.001*x**2)
            return dict(circular=cold,gas=cold+sum(components.values()),vertical_los=components["vertical"]),{}
        with patch.object(zoom,"sample",sample):
            out = zoom.diagnostic(Path("mock"),points,np.linspace(1.,3.,len(points)),np.eye(2)*12.)
        limits = out["motion_shell_cost_change_limits_kms"]
        self.assertAlmostEqual(limits["vertical"],0.)
        self.assertGreater(limits["radial"],0.)
        self.assertGreater(limits["azimuthal_excess"],0.)
        for row in out["triplets"]:
            for field in ("los_sum_kms","false_accel_m_s2","centered_accel_m_s2"):
                values = row[field]
                for mode in ("beam","direct"):
                    parts = values["motion_"+mode]
                    tol = 1.e-10 if field=="los_sum_kms" else 1.e-21
                    self.assertAlmostEqual(sum(parts.values()),values["gas_minus_circular_"+mode],delta=tol)
                    if field!="false_accel_m_s2":
                        self.assertAlmostEqual(parts["vertical"],0.,delta=tol)

    def test_radial_projection_with_tilted_axes(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/"disc.h5"
            write_snapshot(path,5,1.)
            with h5py.File(path,"a") as h:
                h["header"].attrs.update(gamma=5/3,boxlen_ini=.032)
                for j,v in enumerate([1.,0.,0.,1.,10.],1):
                    h[f"hydro/level_5/uold_{j}"] = np.full(32**3,v)
            # n=x, major=y, minor=z. Flow is along the minor axis.
            xy = np.array([[0.,3.],[3.,0.],[3.,3.]])/zoom.KPC_PER_ARCSEC
            parts = {}
            fields,_ = zoom.sample(path,xy,[.5]*3,[1,0,0],[0,1,0],-1,[0]*3,components=parts)
            np.testing.assert_allclose(parts["radial"],3.2*np.sin(zoom.INC)*np.array([1.,0.,.5]))
            np.testing.assert_allclose(parts["vertical"],0.)
            np.testing.assert_allclose(sum(parts.values()),fields["gas"]-fields["circular"])

    def test_reject_bad_axes(self):
        for axis, side in (([0,0,1],1),([1,0,0],0)):
            with self.assertRaises(ValueError):
                zoom.frame([0,0,1],axis,side)

    def test_cli_with_synthetic_flux_and_archived_beam(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            snapshot, gas, source, output = [root/p for p in ("zoom.h5","r00_t00.npz","sources.json","out.json")]
            write_snapshot(snapshot,5,1.)
            with h5py.File(snapshot,"a") as h:
                h["header"].attrs.update(gamma=5/3,boxlen_ini=.032)
                group = h.create_group("hydro/level_5")
                for j,v in enumerate([1.,0.,0.,0.,10.],1):
                    group[f"uold_{j}"] = np.full(32**3,v)
            x,y = zoom.apertures().reshape(-1,2).T
            np.savez(gas,major_arcsec=x,minor_arcsec=y,hi_msun=np.ones_like(x),distance_mpc=9.3)
            source.write_text(json.dumps(dict(inputs={gas.name:zoom.sha256(gas)})))
            argv = ["zoom", *map(str,(snapshot,gas,source,output)),
                    "--center",".5",".5",".5","--normal","0","0","1","--major","1","0","0",
                    "--bulk","0","0","0","--side","1"]
            with patch("sys.argv",argv):
                zoom.main()
                report = json.loads(output.read_text())
                self.assertEqual(len(report["triplets"]),9)
                self.assertEqual(report["sampling"]["gas_missing_apertures"],0)
                self.assertEqual(report["tracer_sha256"],zoom.sha256(gas))
                self.assertTrue(all(t["los_sum_kms"]["gas_beam"]==0 for t in report["triplets"]))
                source.write_text(json.dumps(dict(inputs={gas.name:"changed"})))
                with self.assertRaisesRegex(ValueError,"Tracer differs"):
                    zoom.main()

    def test_ordering_cost_from_gas_on_a_harmonic_mesh(self):
        from ngc1744_beam_null import PROJECTION, RADII
        with tempfile.TemporaryDirectory() as tmp:
            total,bar = [Path(tmp)/name for name in ("total.h5","bar.h5")]
            # Angular spacing exceeds the cell diagonal on both retained rings.
            select = [6,11]
            points = zoom.apertures()[:,select].reshape(-1,2)
            velocity = (np.array([1.,-1.])[:,None,None]*np.array([100.,20.])[:,None]
                        *PROJECTION).ravel()
            for path,strength in ((total,1.),(bar,0.)):
                write_snapshot(path,6,strength)
                with h5py.File(path,"a") as h:
                    h["header"].attrs.update(gamma=5/3,boxlen_ini=.020)
                    if path==bar:
                        continue
                    xyz = np.c_[points*zoom.KPC_PER_ARCSEC/20,np.zeros(len(points))]+.5
                    _,index,_ = zoom.leaf_forces(h,xyz,6,6)
                    self.assertEqual(len(np.unique(index)),len(points))
                    vy = np.zeros(64**3)
                    vy[index] = velocity/(2.0*np.sin(zoom.INC))
                    group = h.create_group("hydro/level_6")
                    for j,v in enumerate([np.ones_like(vy),vy*0,vy,vy*0,10.+.5*vy**2],1):
                        group[f"uold_{j}"] = v

            def run(reference):
                return zoom.diagnostic(total,points,np.ones(len(points)),np.eye(2)*.0001,
                                       center=[.5]*3,normal=[0,0,1],major=[1,0,0],bulk=[0]*3,
                                       side=1,baryon_snapshot=reference)
            out = run(bar)["spherical_halo_mismatch"]
            json.dumps(out,allow_nan=False)
            self.assertEqual(out["radii_kpc"],RADII[select].tolist())
            ratio = np.sqrt(RADII[select[1]]/RADII[select[0]])
            expected = (100.-ratio*20.)/(1.+ratio)*PROJECTION.max()
            for row in out["cases"]:
                self.assertEqual(row["status"],"bounded")
                if row["model"]=="gas":
                    self.assertLessEqual(row["independent_ring_masses"]["upper_kms"],.001)
                    cost = row["ordering_cost_kms"]
                    self.assertLessEqual(cost["lower"],expected)
                    self.assertGreaterEqual(cost["upper"],expected)
            paired = out["forward_ordering_shifts_kms"]["gas_minus_circular"]
            self.assertAlmostEqual(paired["lower"],expected,delta=.001)
            self.assertAlmostEqual(paired["upper"],expected,delta=.001)
            shift = out["ordering_shifts_kms"]
            for mode in ("direct","beam"):
                self.assertGreater(shift["gas_minus_circular_"+mode][0],expected-.1)
            self.assertLessEqual(shift["gas_beam_minus_direct"][0],0.)
            self.assertGreaterEqual(shift["gas_beam_minus_direct"][1],0.)
            with self.assertRaisesRegex(ValueError,"separate"):
                run(total)
            with h5py.File(bar,"a") as h:
                h["header"].attrs["aexp"] = .99
            with self.assertRaisesRegex(ValueError,"scale_factor"):
                run(bar)

    def test_separate_force_map_uses_light_positions_before_mixing(self):
        from scipy.sparse import csr_matrix
        xy = np.array([[1.,0.],[4.,0.],[-1.,0.],[-4.,0.]])/zoom.KPC_PER_ARCSEC
        targets = zoom.apertures()
        coverage = np.zeros(targets.shape[:-1],bool)
        coverage[:,[6,11]] = True
        w = np.zeros((*coverage.shape,4))
        for side in range(2):
            w[side,6,:,2*side:2*side+2] = [.9,.1]
            w[side,11,:,2*side:2*side+2] = [.1,.9]
        def sample(path,points,force_only=False,components=None,**kwargs):
            info = dict(scale_factor=1.,physical_box_kpc=32.,time_unit_seconds=1.)
            if force_only:
                np.testing.assert_array_equal(points[:4],xy)
                # Aperture forces alone cannot constrain the tracer masses.
                return np.r_[np.zeros(4),np.full(len(points)-4,np.nan)],info
            def field(v):
                return np.r_[np.sin(zoom.INC)*np.array([100.,v,-100.,-v]),np.zeros(len(points)-4)]
            return dict(gas=field(20.),circular=field(50.),vertical_los=field(0.)*0),info
        with tempfile.TemporaryDirectory() as tmp, patch.object(zoom,"sample",sample), patch.object(
                zoom,"beam_weights",return_value=(csr_matrix(w.reshape(-1,4)),coverage.ravel())):
            total,bar = Path(tmp)/"total",Path(tmp)/"bar"
            total.touch()
            bar.touch()
            result = zoom.diagnostic(total,xy,np.ones(4),np.eye(2),baryon_snapshot=bar)
        fit = result["spherical_halo_mismatch"]
        self.assertLess(fit["forward_cold_halo"]["circular"]["upper_kms"],1.e-9)
        shift = fit["forward_ordering_shifts_kms"]["gas_minus_circular"]
        for endpoint in ("lower","upper"):
            self.assertAlmostEqual(shift[endpoint],16*np.sin(zoom.INC),delta=2.e-6)

    def test_paired_interval_removes_common_velocity_and_preserves_missing(self):
        fits = {name:dict(status="bracket",ordering_cost_kms=dict(lower=0.,upper=10.))
                for name in ("gas","circular","qumond","halo")}
        fits["halo"] = dict(status="unsupported")
        targets = dict(gas=np.array([105.,95.]),circular=np.array([5.,-5.]),
                       qumond=np.array([6.,-7.]))
        shifts = zoom.forward_shifts(fits,targets)
        self.assertIsNone(shifts["halo_minus_circular"])
        self.assertIsNone(shifts["qumond_minus_halo"])
        self.assertEqual(shifts["gas_minus_circular"],dict(lower=0.,upper=0.,centroid_difference_range=0.))
        self.assertEqual(shifts["qumond_minus_gas"],dict(lower=-3.,upper=3.,centroid_difference_range=3.))
        fits["gas"]["ordering_cost_kms"] = dict(lower=15.,upper=16.)
        with self.assertRaisesRegex(ValueError,"Inconsistent"):
            zoom.forward_shifts(fits,targets)

    def test_missing_circular_estimate_does_not_change_gas_selection(self):
        cases = [dict(model=model,sampling=mode,ordering_cost_kms=dict(lower=1.,upper=2.))
                 for model in ("gas","circular") for mode in ("beam","direct")]
        del cases[2]["ordering_cost_kms"]
        result = zoom.ordering_shifts(cases)
        self.assertIsNone(result["gas_minus_circular_beam"])
        self.assertIsNone(result["circular_beam_minus_direct"])
        self.assertEqual(result["gas_beam_minus_direct"],[-1.,1.])

    def test_matched_cutout_projection_and_beam(self):
        from ngc1744_beam_null import RADII, PROJECTION
        from rar_zoom_source import extract, forces
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/"source.h5"
            write_snapshot(path,5,1.)
            with h5py.File(path,"a") as h:
                h["header"].attrs.update(gamma=5/3,boxlen_ini=.032,omega_m=.315)
                for j,v in enumerate([1.,0.,0.,0.,10.],1):
                    h[f"hydro/level_5/uold_{j}"] = np.full(32**3,v)
                h["particles/ptypep"] = [0,1]
                h["particles/mass"] = [.15,.04]
                for d in (1,2,3):
                    h[f"particles/x_{d}"] = [.5,.5]
            geo = dict(center=[.5]*3,normal=[0,0,1],major=[0,1,0],bulk=[0]*3,side=-1)
            rings = forces(*extract(path,geo["center"],5,32),RADII,geo["normal"],geo["major"])
            points = zoom.apertures().reshape(-1,2)
            xy = np.vstack([points,[0.,0.],[16./zoom.KPC_PER_ARCSEC,0.]])
            speeds,bar,_ = zoom.fixed_fields(path,xy,(5,32),**geo)
            columns = np.array([np.arange(-5,6)%64,32+np.arange(-5,6)])
            for name,field in rings["fields"].items():
                g = np.asarray(field["inward_m_s2"])[:,columns].transpose(1,0,2)
                if name=="baryon":
                    np.testing.assert_allclose(bar[:-2],g.ravel(),atol=1.e-24)
                    self.assertTrue(np.isnan(bar[-2:]).all())
                    continue
                expected = np.sqrt(g*RADII[:,None]*zoom.M_PER_KPC/1.e6)*PROJECTION
                expected[1] *= -1
                np.testing.assert_allclose(speeds[name][:-2],expected.ravel(),atol=1.e-11)
                self.assertTrue(np.isnan(speeds[name][-2:]).all())
            selected = zoom.apertures()[:,[6,11]].reshape(-1,2)
            args = (path,selected,np.ones(len(selected)),np.eye(2)*.0001)
            result = zoom.diagnostic(*args,cutout=(5,32),**geo)
            json.dumps(result,allow_nan=False)
            fit = result["spherical_halo_mismatch"]
            self.assertEqual(fit["radii_kpc"],RADII[[6,11]].tolist())
            self.assertEqual(len(fit["cases"]),8)
            for row in result["triplets"]:
                p = row["los_sum_kms"]["vertical_beam"]
                self.assertIsNone(p["reflected"])
                self.assertIsNone(p["closer_model_reverses"])
            self.assertEqual(set(fit["forward_cold_halo"]),{"gas","circular","qumond","halo"})
            self.assertEqual(fit["forward_cold_halo"]["qumond"]["status"],"bracket")
            self.assertIsNotNone(fit["forward_ordering_shifts_kms"]["qumond_minus_halo"])
            self.assertIsNotNone(fit["ordering_shifts_kms"]["qumond_minus_halo_beam"])
            fit = zoom.diagnostic(*args,cutout=(5,12),**geo)["spherical_halo_mismatch"]
            self.assertEqual(fit["radii_kpc"],RADII[[6,11]].tolist())
            self.assertEqual({c["status"] for c in fit["cases"]},{"unsupported"})
            with self.assertRaisesRegex(ValueError,"only one"):
                zoom.diagnostic(*args,cutout=(5,32),baryon_snapshot=path,**geo)

    def test_vertical_parity_against_two_independent_amr_views(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/"disc.h5"
            write_snapshot(path,5,1.)
            center = [.5+.5/32]*3
            with h5py.File(path,"a") as h:
                h["header"].attrs.update(gamma=5/3,boxlen_ini=.032)
                group = h.create_group("hydro/level_5")
                x,y = [.5-h[f"gravity/level_5/f_{j}"][:]-center[j-1] for j in (1,2)]
                vz = np.random.default_rng(133).normal(size=len(x))
                for j,v in enumerate([np.ones_like(x),-y,x,vz,5.+vz**2],1):
                    group[f"uold_{j}"] = v
            points = zoom.apertures().reshape(-1,2)
            def run(side):
                return zoom.diagnostic(path,points,np.linspace(1.,2.,len(points)),np.eye(2)*36.,
                                       center=center,normal=[0,0,1],major=[1,0,0],side=side,bulk=[0]*3)
            plus,minus = run(1),run(-1)
            # Independent W-only projection for the quadratic identity.
            with h5py.File(path,"a") as h:
                for j in (2,3):
                    h[f"hydro/level_5/uold_{j}"][:] = 0.
            vertical = run(1)
            with h5py.File(path,"a") as h:
                h["hydro/level_5/uold_2"][:] = -y
                h["hydro/level_5/uold_3"][:] = x
                h["hydro/level_5/uold_4"][:] = 0.
            flat = run(1)
            nonzero = set()
            for a,b,c,w in zip(plus["triplets"],minus["triplets"],flat["triplets"],vertical["triplets"],strict=True):
                for mode in ("direct","beam"):
                    for key in ("los_sum_kms","false_accel_m_s2","centered_accel_m_s2"):
                        d = a[key]["vertical_"+mode]
                        other = b[key]["vertical_"+mode]
                        tol = 1.e-11 if key=="los_sum_kms" else 1.e-24
                        self.assertAlmostEqual(d["reflected"],b[key]["gas_"+mode],delta=tol)
                        self.assertAlmostEqual(d["planar"],c[key]["gas_"+mode],delta=tol)
                        self.assertAlmostEqual(d["odd"],-other["odd"],delta=tol)
                        self.assertAlmostEqual(d["even_leakage"],other["even_leakage"],delta=tol)
                        expected = 0. if key=="los_sum_kms" else w[key]["gas_"+mode]
                        self.assertAlmostEqual(d["even_leakage"],expected,delta=tol)
                        if abs(d["even_leakage"])>tol:
                            nonzero.add((mode,key))
            self.assertEqual(nonzero,{(m,k) for m in ("direct","beam")
                                      for k in ("false_accel_m_s2","centered_accel_m_s2")})

    def test_vertical_margin_and_missing_support(self):
        from scipy.sparse import eye
        shape = zoom.apertures().shape[:-1]
        n = int(np.prod(shape))
        vertical = np.random.default_rng(71).normal(size=n)
        gas = vertical.reshape(shape)
        rows = []
        for item in zoom.contrasts(gas,0.):
            rows.append({k:dict(gas_direct=item[k],qumond_direct=item[k],halo_direct=-item[k])
                         for k in ("los_sum_kms","false_accel_m_s2","centered_accel_m_s2")})
        zoom.vertical_parity(rows,[("gas","direct",gas)],np.tile(vertical,2),eye(n),np.ones(n,bool))
        for row in rows:
            v = row["los_sum_kms"]["vertical_direct"]
            self.assertTrue(v["closer_model_reverses"])
            self.assertAlmostEqual(v["planar_margin"],0.)
            self.assertFalse(row["centered_accel_m_s2"]["vertical_direct"]["closer_model_reverses"])
        for values in rows[0].values():
            values["halo_direct"] = None
        zoom.vertical_parity(rows,[("gas","direct",gas)],np.tile(vertical,2),eye(n),np.ones(n,bool))
        self.assertIsNone(rows[0]["los_sum_kms"]["vertical_direct"]["closer_model_reverses"])
