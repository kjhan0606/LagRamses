"""Check registration, matched mass budgets and Fortran map order on artificial discs."""
import gzip
import json
from pathlib import Path
import tempfile
from types import SimpleNamespace
import unittest

import numpy as np

from ddo154_prepare_fixed_source import SOLAR_MASS_G
from ngc1744_beam_transfer import gas_pair, sha256
from ngc1744_fixed_field import stage, errors
from ngc1744_source import (centroid_audit, deposit, prepare, sky_shift, stars, SIZE, PITCH, UNIT_DENSITY, UNIT_LENGTH_CM,
                            LSUN_PER_MJY, HELIUM_FACTOR, KPC_PER_ARCSEC)


class SourceTest(unittest.TestCase):
    def test_cancelling_rings(self):
        x = np.array([-1.,1.,-3.,3.])
        y = np.zeros_like(x)
        edges = np.array([0.,2.,4.])
        signed = np.array([-3.,3.,5.,-1.])
        result = centroid_audit(x,y,signed,[0.,0.,4.,0.],edges)
        np.testing.assert_allclose(result["ring_contributions_disc_arcsec"],[[-1.5,0.],[1.5,0.]])
        np.testing.assert_allclose(result["shift_disc_arcsec"],[0.,0.])
        with self.assertRaises(AssertionError):
            centroid_audit(x,y,signed,[0.,0.,2.,2.],edges)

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
                     signed_hi_msun=[1.e7],hi_msun=[1.e7],annular_hi_msun=[1.e7])
            args = SimpleNamespace(light=root,gas=root,output=root/"out",centre="P3",
                                   aligned=False,config="r00_t00",fill="harmonic",aperture=199.5,ml=.5,sky_sigma=0)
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
            source = args.output/"sources.json"
            field = dict(source_sha256=sha256(source))
            fine = root/"r00_t00.npz"
            pair = gas_pair(source,fine,field)
            self.assertEqual(pair["gravity_config"],pair["tracer_config"])
            with self.assertRaises(ValueError):
                gas_pair(source,fine,field,True)
            self.assertAlmostEqual(report["flux_factor"],1.5)
            relative = report["stellar_minus_gas"]
            np.testing.assert_allclose(relative["signed_disc_arcsec"],[10.5,-604.])
            np.testing.assert_allclose(relative["resolved_disc_arcsec"],[8.,-604.])
            self.assertAlmostEqual(relative["shift_sky_arcsec"],2.5)
            self.assertAlmostEqual(relative["resolved_sky_arcsec"],np.hypot(8.,604.*np.cos(np.deg2rad(62))))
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

    def test_fixed_stellar_mass_across_centres(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            (root/"apertures.csv").write_text(
                "aperture_semimajor_arcsec,p3_corrected_mJy,area_restored_mJy\n199.5,9,6\n")
            for centre, flux, offset in [("P3", [1.,7.], 3.), ("HI", [-1.,5.], 0.)]:
                np.savez(root/f"{centre}_light.npz",major_arcsec=[-5.,5.],minor_arcsec=[0.,0.],
                         mean=flux,mean_circular=np.full(2,np.mean(flux)),origin_in_hi_disc_arcsec=[offset,0.])
            fine = root/"r00_t00.npz"
            np.savez(fine,major_arcsec=[0.],minor_arcsec=[0.],distance_mpc=9.3,
                     signed_hi_msun=[1.e7],hi_msun=[1.e7],annular_hi_msun=[1.e7])
            out = root/"out"
            prepare(SimpleNamespace(light=root,gas=root,output=out,centre="HI",stellar_mass_from="P3",
                aligned=False,config="r00_t00",fill="mean",aperture=199.5,ml=.5,sky_sigma=0))
            source = out/"sources.json"
            report = json.loads(source.read_text())
            self.assertAlmostEqual(report["native_stellar_msun"]/LSUN_PER_MJY,3.)
            self.assertAlmostEqual(report["stellar_mass_msun"]/LSUN_PER_MJY,6.)
            fixed = gas_pair(source,fine,dict(source_sha256=sha256(source)))["fixed"]
            self.assertEqual(fixed["stellar_mass_centre"],"P3")
            self.assertAlmostEqual(fixed["stellar_scale"],2.)
            for name in ("P3_light.npz","HI_light.npz"):
                self.assertEqual(fixed["stellar_inputs"][name],sha256(root/name))
            axis = (np.arange(SIZE)+.5-SIZE/2)*PITCH
            for name,x in [("resolved",5.),("circular",0.)]:
                data = np.loadtxt(out/f"{name}_disc_map_code.dat.gz",skiprows=2).reshape(SIZE,SIZE,2)
                mass = data*UNIT_DENSITY*UNIT_LENGTH_CM**3/SIZE**2/SOLAR_MASS_G
                np.testing.assert_allclose(mass.sum(axis=(0,1)),[6*LSUN_PER_MJY,1.e7*HELIUM_FACTOR])
                self.assertAlmostEqual(axis@mass[:,:,0].sum(0)/mass[:,:,0].sum(),x*KPC_PER_ARCSEC)

    def test_shifted_aperture_and_signed_flux(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            geometry = dict(pixel_to_east_north_arcsec=[[-.75,0],[0,.75]],
                            large_scale_sky_rms_MJy_sr=.02)
            (root/"geometry.json").write_text(json.dumps(geometry))
            (root/"apertures.csv").write_text(
                "aperture_semimajor_arcsec,p3_corrected_mJy,area_restored_mJy,sky_response_mJy_per_MJy_sr\n"
                "199.5,9,6,50\n")
            light = dict(major_arcsec=np.array([-5.,5.]), minor_arcsec=np.zeros(2),
                         mean=np.array([-1.,5.]),mean_circular=np.array([2.,2.]),
                         origin_in_hi_disc_arcsec=[0.,0.])
            np.savez(root/"HI_light.npz",**light)
            np.savez(root/"r10_t00.npz",major_arcsec=[0.],minor_arcsec=[5.],distance_mpc=9.3,
                     signed_hi_msun=[1.e7],hi_msun=[1.e7],annular_hi_msun=[1.e7])
            fine = root/"r00_t00.npz"
            np.savez(fine,hi_msun=[2.e7])
            for sigma in (-1,1):
                out = root/str(sigma)
                prepare(SimpleNamespace(light=root,gas=root,output=out,centre="HI",
                    aligned=False,config="r10_t00",fill="mean",aperture=199.5,ml=.5,sky_sigma=sigma))
                result = json.loads((out/"sources.json").read_text())
                pixel = sigma*.02*1e9*np.deg2rad(.75/3600)**2
                self.assertAlmostEqual(result["negative_mJy"],1+pixel)
                self.assertAlmostEqual(result["stellar_mass_msun"]/LSUN_PER_MJY,
                                       (4-2*pixel)*.5*9/(6-sigma))
                self.assertIn("geometry.json",result["inputs"])
            source = out/"sources.json"
            field = dict(source_sha256=sha256(source))
            coarse = root/"r10_t00.npz"
            pair = gas_pair(source,fine,field,True)
            self.assertEqual(pair["gravity_config"],"r10_t00")
            self.assertEqual(pair["tracer_config"],"r00_t00")
            self.assertNotEqual(pair["map_sha256"][fine.name],pair["map_sha256"][coarse.name])
            with self.assertRaises(ValueError):
                gas_pair(source,fine,field)
            with self.assertRaises(ValueError):
                gas_pair(source,coarse,field,True)
            with self.assertRaises(ValueError):
                gas_pair(source,fine,dict(source_sha256="wrong"),True)
            for path in (fine,coarse):
                data = path.read_bytes()
                path.write_bytes(b"changed")
                with self.assertRaisesRegex(ValueError,"differs"):
                    gas_pair(source,fine,field,True)
                path.write_bytes(data)
            with self.assertRaisesRegex(ValueError,"negative annulus"):
                stars(light,"mean",False,1.,pixel_shift=3.)
            with self.assertRaises(ValueError):
                sky_shift(geometry,2)

    def test_force_error(self):
        force = np.ones((3,16,16,16))
        source = {"unit_length_cm":UNIT_LENGTH_CM}
        _, record = errors(force,force,source)
        self.assertEqual(record["max_tangential_error_m_s2"],0)
        with self.assertRaises(ValueError):
            errors(force*1.01,force,source)

    def test_crossed_maps_preserve_spatial_profile(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            (root/"apertures.csv").write_text(
                "aperture_semimajor_arcsec,p3_corrected_mJy,area_restored_mJy\n199.5,9,6\n")
            np.savez(root/"P3_light.npz",major_arcsec=[5.],minor_arcsec=[0.],
                     mean=[2.],mean_circular=[2.],origin_in_hi_disc_arcsec=[0.,0.])
            fine,coarse = "r00_t00","r10_t00"
            for name,x,mass in ((fine,5.,2.e7),(coarse,-10.,1.e7)):
                np.savez(root/(name+".npz"),major_arcsec=[x],minor_arcsec=[0.],distance_mpc=9.3,
                         signed_hi_msun=[mass],hi_msun=[mass],annular_hi_msun=[mass])
            tracer = root/"r00_t00.npz"
            original = sha256(tracer)
            for shape,norm,x,scale,total in ((fine,coarse,5.,.5,1.e7),(coarse,fine,-10.,2.,2.e7)):
                out = root/shape
                prepare(SimpleNamespace(light=root,gas=root,output=out,centre="P3",aligned=False,
                    config=shape,mass_from=norm,fill="mean",aperture=199.5,ml=.5,sky_sigma=0))
                source = out/"sources.json"
                pair = gas_pair(source,tracer,dict(source_sha256=sha256(source)),shape==coarse)
                self.assertEqual(pair["mass_config"],norm)
                self.assertEqual(pair["map_sha256"][tracer.name],original)
                self.assertEqual(len(pair["map_sha256"]),2)
                self.assertAlmostEqual(json.loads(source.read_text())["gas_scale"],scale)
                with gzip.open(out/"resolved_disc_map_code.dat.gz","rt") as stream:
                    pixels = np.loadtxt(stream,skiprows=2,usecols=1).reshape(SIZE,SIZE)
                grams = pixels*UNIT_DENSITY*UNIT_LENGTH_CM**3/SIZE**2
                np.testing.assert_allclose(grams.sum()/SOLAR_MASS_G,total*HELIUM_FACTOR,rtol=1e-11)
                axis = (np.arange(SIZE)+.5-SIZE/2)*PITCH
                self.assertAlmostEqual(axis@pixels.sum(0)/pixels.sum(),x*KPC_PER_ARCSEC)
