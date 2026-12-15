import tempfile
import unittest
from pathlib import Path

import numpy as np

from check_fdm_grafic_phase import read_grafic
from prepare_fdm_signed import prepare, configure


class SignedReader(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.run = Path(tmp.name)
        self.source = self.run / "signed.npz"
        self.k = 2*np.pi*.67/25
        self.data = dict(schema="rar_signed_v1", z=49, H_km_s_Mpc=13000., H0=67., ombh2=.022,
                         fdmh2=.12, mass_eV=1e-22, k_Mpc_inv=self.k*np.array([.5, 2., 16.]),
                         delta_baryon=[1., 3., -3.], delta_fdm=[-2., -2., 4.],
                         v_newtonian_baryon=[1., 1., -5.], v_newtonian_fdm=[-2., -2., 7.])

    def test_read(self):
        np.savez(self.source, **self.data)
        prepare(self.run, self.source)
        x, _, z = np.indices((32,)*3)
        a, b = 2*np.pi*x/32+.3, np.pi*z/2-.7
        scale = .001*self.k/(2*260)
        db = scale*(2*np.cos(a) - np.cos(b))
        df = scale*(-2*np.cos(a) + 2*np.cos(b))
        for key, expected in dict(deltab=db, deltac=df, delta=(22*db+120*df)/142,
                                  velbx=-.0005*np.sin(a), velcx=.001*np.sin(a),
                                  velbz=.0001875*np.sin(b), velcz=-.00025*np.sin(b), velcy=0).items():
            header, values = read_grafic(self.run / "ic" / ("ic_" + key))
            np.testing.assert_allclose(values, expected, atol=1e-14, rtol=1e-6)
            np.testing.assert_allclose([header[i] for i in (3, 7, 8, 10, 11)],
                                       [25/.67/32, .02, .142/.67**2, 67., .022/.67**2])
        with self.assertRaises(FileExistsError):
            prepare(self.run, self.source)

    def test_schedule(self):
        template = Path(__file__).with_name("fdm_grafic_phase.nml")
        for z in (19,49,99):
            root = self.run/str(z)
            root.mkdir()
            np.savez(self.source, **(self.data | dict(z=z)))
            prepare(root,self.source)
            with self.assertRaises(ValueError):
                configure(root,template,49 if z==19 else 19)
            a = configure(root,template,z)
            self.assertEqual(a,float(np.float32(1/(1+z))))
            lines = (root/"signed.nml").read_text().splitlines()
            for value in ("h0=67.0",f"aout={a}","noutput=1","nstepmax=0","fbackup=1000000000"):
                self.assertIn(" "+value,lines)

    def test_reject(self):
        for change in (dict(k_Mpc_inv=[.01, .1, 1.]), dict(H0=67.36), dict(delta_fdm=[1., np.nan, 3.]),
                       dict(schema="raw"), dict(k_Mpc_inv=[.01, 4., 3.])):
            np.savez(self.source, **(self.data | change))
            with self.assertRaises(ValueError):
                prepare(self.run, self.source)
            self.assertFalse((self.run / "ic").exists())

    def test_relative_check_before_staging(self):
        import json
        vectors = [(1,0,0),(0,0,8),(2,-3,6)]
        rows = []
        for mode in vectors:
            k = self.k*np.linalg.norm(mode)
            q = np.asarray(mode)*2*np.pi/32
            velocity = np.interp(np.log(k),np.log(self.data['k_Mpc_inv']),[3.,3.,-12.])
            factor = q@np.sin(q)/(q@q)
            vb = np.interp(np.log(k),np.log(self.data["k_Mpc_inv"]),self.data["v_newtonian_baryon"])
            rows.append(dict(gas_velocity=vb,wave_velocity=vb-velocity,z=49,vector=mode,k_Mpc_inv=k,status='consistent',response=factor,
                             gas_minus_wave_velocity=velocity,centred_velocity=factor*velocity))
        np.savez(self.source,**self.data)
        path = self.run/'reader_modes.json'
        for change,exc in ((dict(status='unresolved_precision'),ValueError),
                           (dict(z=19),ValueError),(dict(centred_velocity=0.),AssertionError)):
            path.write_text(json.dumps(rows[:2]+[rows[2]|change]))
            with self.assertRaises(exc):
                prepare(self.run,self.source,oblique=True,continuity=path)
            self.assertFalse((self.run/'ic').exists())
        # A common velocity offset leaves every gas-minus-wave check unchanged.
        path.write_text(json.dumps([row | dict(gas_velocity=row["gas_velocity"]+1,
                                               wave_velocity=row["wave_velocity"]+1) for row in rows]))
        with self.assertRaises(AssertionError):
            prepare(self.run,self.source,oblique=True,continuity=path)
        self.assertFalse((self.run/"ic").exists())
        path.write_text(json.dumps(rows))
        prepare(self.run,self.source,oblique=True,continuity=path)
        self.assertEqual(len(json.loads((self.run/'signed_modes.json').read_text())['reader_continuity']),3)

    def test_grid_force_and_source_budget(self):
        import json
        from analyze_qumond_spherical_reference import periodic_poisson, fourth_order_force
        from prepare_fdm_signed import gravity_response

        vectors = [(1,0,0), (0,0,8), (2,-3,6)]
        frames, counts, sources = [], [], []
        for vector in vectors:
            q = 2*np.pi*np.array(vector)/32
            theta = np.einsum("i,ijkl->jkl", q, np.indices((32,)*3)) + .38
            phi = periodic_poisson(np.cos(theta)/(4*np.pi), 1.)
            force = fourth_order_force(phi, 1.)
            expected = -gravity_response(vector)[:,None,None,None]*np.sin(theta)/np.linalg.norm(q)
            np.testing.assert_allclose(force, expected, atol=2e-13)
            k = self.k*np.linalg.norm(vector)
            base = dict(z=49, vector=vector, k_Mpc_inv=k)
            b, w = (np.interp(np.log(k), np.log(self.data["k_Mpc_inv"]), self.data["delta_"+species])
                    for species in ("baryon", "fdm"))
            frames.append(dict(**base, synchronous_baryon=b, synchronous_fdm=w, k_over_Hconf=k*299792.458/260))
            for species, density in (("baryon", b+.2), ("fdm", w+.1)):
                vel = np.interp(np.log(k),np.log(self.data["k_Mpc_inv"]),self.data["v_newtonian_"+species])
                counts.append(dict(**base, species=species, synchronous=density, count=density-.3,
                                   velocity=vel*.99,growth=vel*.98,status="consistent"))
            factor = -75*(100/299792.458)**2
            direct = factor*(.022*(b+.2)+.12*(w+.1))
            sources.append(dict(**base, matter_sync=direct, matter_count=direct-factor*.142*.3, k2_psi=-1.e-6))
        np.savez(self.source, **self.data)
        (self.run/"density_frames.json").write_text(json.dumps(frames))
        (self.run/"gravity_sources.json").write_text(json.dumps(sources))
        path = self.run/"coordinate_counts.json"
        for key, value in (("status", "mismatch"), ("count", 9.), ("velocity",-counts[-1]["velocity"]), ("z", 99), ("k_Mpc_inv", .4)):
            path.write_text(json.dumps(counts[:-1]+[counts[-1] | {key: value}]))
            with self.assertRaises((ValueError, AssertionError)):
                prepare(self.run, self.source, oblique=True, gravity=self.run)
            self.assertFalse((self.run/"ic").exists())
        path.write_text(json.dumps(counts))
        prepare(self.run, self.source, oblique=True, gravity=self.run)
        rows = json.loads((self.run/"signed_modes.json").read_text())["gravity_forecast"]
        self.assertEqual(len(rows), 3)
        for row in rows:
            for item in row["velocity_budget"].values():
                self.assertAlmostEqual(item["interpolation_shift"],.01*item["interpolated"])
                self.assertAlmostEqual(item["staged_minus_count_growth"],.02*item["interpolated"])
            self.assertAlmostEqual(row["longitudinal_minus_psi"],
                                   row["direct_sync_minus_psi"]+row["interpolation_shift"]+row["mesh_shift"], places=17)
            self.assertAlmostEqual(np.dot(row["vector"], row["transverse_xyz"]), 0., places=17)
        self.assertGreater(np.linalg.norm(rows[-1]["transverse_xyz"]), 1e-12)

    def test_producer_to_reader(self):
        import importlib.machinery
        import json
        import os
        from types import SimpleNamespace
        if "FDM_LAGCAMB" not in os.environ:
            self.skipTest("Set FDM_LAGCAMB to the lagCAMB source checkout")
        path = Path(os.environ["FDM_LAGCAMB"])/"camb/tests"
        # Load only the array helpers, without importing a compiled CAMB extension.
        import sys
        from unittest.mock import patch
        with patch.dict(sys.modules):
            spec = importlib.machinery.ModuleSpec("fdm_helpers",None,is_package=True)
            sys.modules["fdm_helpers"] = SimpleNamespace(__path__=[str(path)],__spec__=spec)
            continuity = importlib.import_module("fdm_helpers.fdm_continuity")
            exporter = importlib.import_module("fdm_helpers.fdm_export")
            gauge = importlib.import_module("fdm_helpers.fdm_density_gauge")
        k = self.k*np.array([.5,1.,7.,8.,16.])
        d = np.array([2.,4.,-3.,6.,7.])[:,None]/(1+continuity.REDSHIFTS)**2
        fields = dict(delta_baryon=d,delta_fdm=-2*d,v_newtonian_baryon=2*d,v_newtonian_fdm=-4*d)
        dm = SimpleNamespace(f_axion=1,omega_axion_h2=0,m_axion=1.e-22)
        params = SimpleNamespace(DarkMatter=dm,omnuh2=0,omk=0,H0=67.,ombh2=.022,omch2=.12)
        result = SimpleNamespace(Params=params,hubble_parameter=lambda z:13000.)
        table = SimpleNamespace(q=k,transfer_z=lambda key,i:fields[key][:,i]/k**2)
        exporter.export_pure(result,table,self.run)
        modes = self.run/"reader_modes.json"
        modes.write_text(json.dumps(continuity.reader_modes(k,d,-2*d,2*d,-4*d)))
        for z in continuity.CENTRES:
            root = self.run/str(z)
            root.mkdir()
            prepare(root,self.run/f"signed_z{z}.npz",oblique=True,continuity=modes)
            report = json.loads((root/"signed_modes.json").read_text())
            self.assertEqual([r["z"] for r in report["reader_continuity"]],[z]*3)
            for label,key in (("gas_velocity","velb"),("wave_velocity","velc")):
                transferred = np.array([r[label] for r in report["reader_continuity"]])
                recovered = -np.array(report["amplitudes"][key])*report["k_Mpc_inv"]
                recovered *= (1+z)/(13000.*report["curvature_amplitude"])
                np.testing.assert_allclose(recovered,transferred,atol=0.,rtol=1.e-12)
                components = [read_grafic(root/"ic"/("ic_"+key+axis))[1] for axis in "xyz"]
                density = read_grafic(root/"ic"/("ic_delta"+key[-1]))[1]
                fft = np.fft.fftn([density,*components],axes=(1,2,3),norm="forward")
                for i,vector in enumerate(report["vectors"]):
                    projection = fft[(slice(None),*vector)]*2*np.exp(-1j*report["offsets_rad"][i])
                    direction = np.array(vector)/np.linalg.norm(vector)
                    expected = report["amplitudes"][key][i]*direction
                    np.testing.assert_allclose(1j*projection[1:],expected,rtol=2.e-6,atol=1.e-12)
                    expected_d = report["amplitudes"]["delta"+key[-1]][i]
                    np.testing.assert_allclose(projection[0],expected_d,rtol=2.e-6,atol=0.)

        # A time-independent curvature shifts both coordinate densities without changing their growth.
        vectors = np.array([(1,0,0),(0,0,8),(2,-3,6)])
        target = self.k*np.linalg.norm(vectors,axis=1)
        take = [1,3,2]
        transfer = {key:value[take] for key,value in fields.items()}
        shift = np.array([.00001,-.00002,.00003])
        hconf = 13000./299792.458/(1+continuity.REDSHIFTS)
        transfer.update(H=np.broadcast_to(hconf,transfer["delta_baryon"].shape),
                        v_newtonian_cdm=d[take],etak=np.broadcast_to(
                            (-shift*target/3)[:,None],transfer["delta_baryon"].shape))
        counts = gauge.count_rows(vectors,target,transfer)
        self.assertEqual({row["status"] for row in counts},{"consistent"})
        (self.run/"coordinate_counts.json").write_text(json.dumps(counts))
        frames,sources = [],[]
        for z in continuity.CENTRES:
            for i,(mode,ki) in enumerate(zip(vectors,target,strict=True)):
                base = dict(z=z,vector=mode.tolist(),k_Mpc_inv=ki)
                b = 1.*np.array([4.,6.,-3.])[i]/(1+z)**2
                frames.append(dict(**base,synchronous_baryon=b,synchronous_fdm=-2*b,
                                   k_over_Hconf=ki*299792.458*(1+z)/13000))
                factor = -1.5*(100/299792.458)**2*(1+z)
                sync = factor*(.022*b-.24*b)
                sources.append(dict(**base,matter_sync=sync,matter_count=sync+factor*.142*shift[i],k2_psi=sync))
        (self.run/"density_frames.json").write_text(json.dumps(frames))
        (self.run/"gravity_sources.json").write_text(json.dumps(sources))
        for z in continuity.CENTRES:
            from check_fdm_first_force import signed_projection, paired_shift
            from analyze_qumond_spherical_reference import periodic_poisson, fourth_order_force
            paths, forces = [], []
            for definition in ("synchronous","count"):
                root = self.run/f"{z}_{definition}"
                root.mkdir()
                paths.append(root/"ic")
                prepare(root,self.run/f"signed_z{z}.npz",oblique=True,continuity=modes,
                        gravity=self.run,direct_density=definition)
                report = json.loads((root/"signed_modes.json").read_text())
                self.assertEqual(report["density_convention"],"direct_"+definition)
                self.assertNotIn("gravity_forecast",report)
                for row in report["direct_gravity_forecast"]:
                    expected = next(r for r in sources if r["z"]==z and r["vector"]==row["vector"])
                    field = "matter_count" if definition=="count" else "matter_sync"
                    np.testing.assert_allclose(row["source"],expected[field],rtol=1.e-12,atol=0.)
                delta = read_grafic(root/"ic/ic_delta")[1].astype(float)
                a = 1/(1+z)
                phi = periodic_poisson(delta,1/32)*1.5*(.142/.67**2)*a/(4*np.pi)
                force = fourth_order_force(phi,1/32)
                rho = [read_grafic(root/"ic"/name)[1].astype(float) for name in ("ic_deltab","ic_deltac")]
                parts = np.stack([fourth_order_force(periodic_poisson(d,1/32)*1.5*(weight/.67**2)*a/(4*np.pi),1/32)
                                  for d,weight in zip(rho,(.022,.12),strict=True)])
                forces.append(signed_projection(force,report,a,components=parts))
                for row in forces[-1]:
                    self.assertLess(max(row["source_budget"]["relative_to_own_source"]),3.e-5)
                wrong = "direct_count" if definition=="synchronous" else "direct_synchronous"
                with self.assertRaises(AssertionError):
                    signed_projection(force,report | dict(density_convention=wrong),a)
            shifts = paired_shift(*forces)
            for item in shifts:
                self.assertEqual(item["status"],"resolved")
                matrix = np.asarray(item["shift_error_budget"]["gram_over_budget_squared"])
                np.testing.assert_allclose(matrix.sum(),(item["absolute_error"]/item["budget"])**2,
                                           atol=1.e-12,rtol=1.e-6)
                np.testing.assert_allclose(item["sine_shift"],item["expected_shift"],rtol=1.e-4,atol=1.e-18)
            with self.assertRaisesRegex(ValueError,"density pairing"):
                paired_shift(*forces[::-1])
            for field in ("velb","velc"):
                for axis in "xyz":
                    left,right = [(p/("ic_"+field+axis)).read_bytes() for p in paths]
                    self.assertEqual(left,right)
            for field in ("delta","deltac","deltab"):
                left,right = [read_grafic(p/("ic_"+field))[1] for p in paths]
                fft = np.fft.fftn(right-left,norm="forward")
                for i,mode in enumerate(vectors):
                    actual = 2*fft[tuple(mode)]*np.exp(-1j*report["offsets_rad"][i])
                    np.testing.assert_allclose(actual,shift[i]*report["curvature_amplitude"],rtol=1.e-4,atol=0.)

    def test_reject_inconsistent_coordinate_fields(self):
        from prepare_fdm_signed import direct_pair
        base = dict(count=1.25,synchronous=1.,newtonian=1.5,volume_shift=-.25,velocity=1.,growth=1.)
        for change,msg in ((dict(volume_shift=-.2),"volume conversion"),
                           (dict(synchronous=.9),"between species"),
                           (dict(newtonian=np.nan),"Incomplete")):
            row = dict(direct_fields=dict(baryon=base,fdm=base | change),k_Mpc_inv=self.k)
            with self.assertRaisesRegex(ValueError,msg):
                direct_pair([row],"count",.022,.12,49,13000.)
