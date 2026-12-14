"""Check registration, matched mass budgets and Fortran map order on artificial discs."""
import gzip
import json
from pathlib import Path
import tempfile
from types import SimpleNamespace
import unittest

import numpy as np

from ddo154_prepare_fixed_source import SOLAR_MASS_G
from ngc1744_fixed_field import stage, errors
from ngc1744_source import (deposit, prepare, SIZE, PITCH, UNIT_DENSITY, UNIT_LENGTH_CM,
                            LSUN_PER_MJY, HELIUM_FACTOR, KPC_PER_ARCSEC)


class SourceTest(unittest.TestCase):
    def test_guard(self):
        for x,m in [(33.,1.),(0.,-1.),(0.,float("nan"))]:
            with self.assertRaises(ValueError):
                deposit(np.array([x]),np.zeros(1),np.array([m]))

    def test_pair(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            (root/"apertures.csv").write_text(
                "aperture_semimajor_arcsec,p3_corrected_mJy,area_restored_mJy\n199.5,9,6\n")
            np.savez(root/"P3_light.npz", major_arcsec=[-5.,5.],minor_arcsec=[0.,0.],
                     harmonic=[-1.,5.],harmonic_circular=[2.,2.],origin_in_hi_disc_arcsec=[3.,-4.])
            np.savez(root/"r00_t00.npz",major_arcsec=[0.],minor_arcsec=[600.],distance_mpc=9.3,
                     hi_msun=[1.e7],annular_hi_msun=[1.e7])
            args = SimpleNamespace(light=root,gas=root,output=root/"out",centre="P3",
                                   aligned=False,config="r00_t00",fill="harmonic",aperture=199.5,ml=.5)
            prepare(args)
            stage(SimpleNamespace(source=args.output,root=root,star_height=.3,gas_height=.2))
            for morph in ("resolved","circular"):
                n, q = (root/morph/model for model in ("newtonian","qumond"))
                self.assertEqual((n/"disc_map_code.dat").read_bytes(),(q/"disc_map_code.dat").read_bytes())
                text = (q/"effective.nml").read_text()
                for setting in ("use_mond=.true.","gravity_type=-6","nstepmax=1","levelmax=8","static=.true."):
                    self.assertIn(" "+setting+"\n",text)
                self.assertEqual(text.replace("use_mond=.true.","use_mond=.false."),
                                 (n/"effective.nml").read_text())
            report = json.loads((args.output/"sources.json").read_text())
            self.assertAlmostEqual(report["flux_factor"],1.5)
            axis = (np.arange(SIZE)+.5-SIZE/2)*PITCH
            for name,x in [("resolved",8.),("circular",3.)]:
                with gzip.open(args.output/f"{name}_disc_map_code.dat.gz","rt") as f:
                    self.assertEqual(f.readline().strip(),"LAGRAMSES_DISC_MAP_V1")
                    n,dx = map(float,f.readline().split())
                    self.assertEqual((n,dx),(512,1/512))
                    # Decode x-fast rows independently in cgs.
                    data = np.loadtxt(f).reshape(SIZE,SIZE,2)*UNIT_DENSITY*UNIT_LENGTH_CM**3*dx**2/SOLAR_MASS_G
                totals = data.sum(axis=(0,1))
                np.testing.assert_allclose(totals,[3*LSUN_PER_MJY,1.e7*HELIUM_FACTOR])
                np.testing.assert_allclose(axis@data.sum(0)/totals,[x*KPC_PER_ARCSEC,0],atol=1e-11)
                np.testing.assert_allclose(axis@data.sum(1)/totals,[-4*KPC_PER_ARCSEC,600*KPC_PER_ARCSEC])

    def test_force_error(self):
        force = np.ones((3,16,16,16))
        source = {"unit_length_cm":UNIT_LENGTH_CM}
        _, record = errors(force,force,source)
        self.assertEqual(record["max_tangential_error_m_s2"],0)
        with self.assertRaises(ValueError):
            errors(force*1.01,force,source)
