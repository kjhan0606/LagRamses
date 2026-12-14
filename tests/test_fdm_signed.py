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
            rows.append(dict(z=49,vector=mode,k_Mpc_inv=k,status='consistent',response=factor,
                             gas_minus_wave_velocity=velocity,centred_velocity=factor*velocity))
        np.savez(self.source,**self.data)
        path = self.run/'reader_modes.json'
        for change,exc in ((dict(status='unresolved_precision'),ValueError),
                           (dict(z=19),ValueError),(dict(centred_velocity=0.),AssertionError)):
            path.write_text(json.dumps(rows[:2]+[rows[2]|change]))
            with self.assertRaises(exc):
                prepare(self.run,self.source,oblique=True,continuity=path)
            self.assertFalse((self.run/'ic').exists())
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
            frames.append(dict(**base, synchronous_baryon=b, synchronous_fdm=w))
            for species, density in (("baryon", b+.2), ("fdm", w+.1)):
                counts.append(dict(**base, species=species, synchronous=density, count=density-.3, status="consistent"))
            factor = -75*(100/299792.458)**2
            direct = factor*(.022*(b+.2)+.12*(w+.1))
            sources.append(dict(**base, matter_sync=direct, matter_count=direct-factor*.142*.3, k2_psi=-1.e-6))
        np.savez(self.source, **self.data)
        (self.run/"density_frames.json").write_text(json.dumps(frames))
        (self.run/"gravity_sources.json").write_text(json.dumps(sources))
        path = self.run/"coordinate_counts.json"
        for key, value in (("status", "mismatch"), ("count", 9.), ("z", 99), ("k_Mpc_inv", .4)):
            path.write_text(json.dumps(counts[:-1]+[counts[-1] | {key: value}]))
            with self.assertRaises((ValueError, AssertionError)):
                prepare(self.run, self.source, oblique=True, gravity=self.run)
            self.assertFalse((self.run/"ic").exists())
        path.write_text(json.dumps(counts))
        prepare(self.run, self.source, oblique=True, gravity=self.run)
        rows = json.loads((self.run/"signed_modes.json").read_text())["gravity_forecast"]
        self.assertEqual(len(rows), 3)
        for row in rows:
            self.assertAlmostEqual(row["longitudinal_minus_psi"],
                                   row["direct_sync_minus_psi"]+row["interpolation_shift"]+row["mesh_shift"], places=17)
            self.assertAlmostEqual(np.dot(row["vector"], row["transverse_xyz"]), 0., places=17)
        self.assertGreater(np.linalg.norm(rows[-1]["transverse_xyz"]), 1e-12)
