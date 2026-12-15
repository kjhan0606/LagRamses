from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
from scipy.io import FortranFile

import paired_parent_ic as ic
import qumond_parent_spectra as spec

sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"tests"))
from check_qumond_parent_step import restrict,read


class Paired(unittest.TestCase):
    def test_offset_and_high_frequency_rejection(self):
        n = 64
        mask,wave,_,_ = ic.support(n,ic.BOX)
        cube = np.random.default_rng(44).normal(size=(n,)*3)
        modes = np.fft.rfftn(cube,norm="forward")[mask]
        for level,expected in restrict(cube).items():
            actual = ic.average(modes,wave,n,2**level)
            np.testing.assert_allclose(actual,expected,atol=1.e-14,rtol=0)

    def test_branches(self):
        n = 32
        raw = np.random.default_rng(69).normal(size=(n,)*3).astype("<f4")*.01
        cfg = dict(reference=dict(z=49,h=.6736,force_pnorm=1.))
        with tempfile.TemporaryDirectory() as tmp,patch.object(spec,"N",n):
            base = Path(tmp)
            for name,key,omega in (("lcdm","lcdm",.315),("qumond","qumond_baryon_only_gr",.0493017)):
                cfg[key] = dict(omega_m=omega,music_pnorm=4.,vfact_scale=3.,
                                music_vfact_km_s_per_Mpc_h=10.,target_vfact_km_s_per_Mpc_h=30.)
                path = base/("ics_"+name)/"level_008"
                path.mkdir(parents=True)
                for field in ic.GAS+(ic.CDM if name=="lcdm" else ()):
                    ic.store(path/("ic_"+field),raw,omega)
            output = base/"pair"
            report = ic.prepare(base,output,cfg,n)
            for level,expected in restrict(raw).items():
                size = 2**level
                for name in ("lcdm","qumond"):
                    path = output/name/f"ic{level}"
                    self.assertEqual(len(report[name][size]),11 if name=="lcdm" else 5)
                    for field in ic.GAS+ic.CDM:
                        file = path/("ic_"+field)
                        if name=="qumond" and field in ic.CDM:
                            self.assertFalse(file.exists())
                            continue
                        if name=="qumond":
                            cube = read(file,size)
                        else:
                            with FortranFile(file,"r") as f:
                                header = f.read_record("u1")[12:].view("<f4")
                                np.testing.assert_allclose(header[[5,8]],[.315,.0493017])
                                cube = np.stack([f.read_reals("<f4").reshape(size,size) for _ in range(size)])
                        scale = 1.5 if field.startswith("vel") else .5
                        np.testing.assert_allclose(cube,expected*scale,atol=1.e-10,rtol=1.e-7)
            # Independent leaf inventory minus the uniform coarse gas momentum.
            from paired_step_inventory import reference
            for name in ("lcdm","qumond"):
                total,_,cold = reference(output/name,name)
                coarse = output/name/"ic4"
                def stored(field):
                    with FortranFile(coarse/("ic_"+field),"r") as f:
                        f.read_record("u1")
                        return np.stack([f.read_reals("<f4") for _ in range(16)]).astype(float)
                unit = float(np.float32(25/.6736))*float(np.float32(67.36))/float(np.float32(.02))
                baseline = np.array([np.mean((1+stored("deltab"))*stored(v)) for v in ic.GAS[1:]])
                difference = total[1:]*unit/(1-cold)-baseline
                measured = report[name]["gas_restriction"]["refined"]["delta_momentum_per_box_gas_mass_kms"]
                np.testing.assert_allclose(difference,measured,atol=1.e-16,rtol=0.)
            with self.assertRaises(FileExistsError):
                ic.prepare(base,output,cfg,n)

    def test_periodic_cic_and_directional_derivative(self):
        from paired_parent_cic import deposit
        d = np.zeros((3,4,4,4))
        d[:,0,0,0] = [-.4,.25,0]
        exact,first = deposit(d)
        self.assertAlmostEqual(exact[0,1,3],.1)
        self.assertAlmostEqual(exact[0,0,0],-.55)
        self.assertAlmostEqual(first[0,0,3],.4)
        self.assertAlmostEqual(first[0,1,0],.25)
        self.assertEqual(first[0,1,3],0)
        eps = 1.e-5
        small,_ = deposit(d*eps)
        np.testing.assert_allclose(small/eps,first,atol=1.1e-6)
        d[:] = np.array([1.25,-.5,0])[:,None,None,None]
        np.testing.assert_array_equal(deposit(d),0.)

    def test_longitudinal_lattice_and_force_budget(self):
        from paired_parent_cic import response
        n = 16
        z,y,x = np.indices((n,n,n))
        d = np.zeros((3,n,n,n))
        d[0] = .01*np.sin(2*np.pi*x/n)
        gas = -.01*2*np.pi/ic.BOX*np.cos(2*np.pi*x/n)
        row = response(gas,d)["bands"][-1]
        expected = 1.5*67.36**2*50**2*1.e6*.315*.01/(.6736*3.085677581491367e22*np.sqrt(2))
        self.assertAlmostEqual(row["linear_total_rms"]/expected,1.)
        self.assertLess(row["deposited_minus_directional_rms"]/expected,1.e-12)
        d[1] = .02*np.cos(2*np.pi*x/n)*np.cos(2*np.pi*y/n)
        for row in response(gas,d)["bands"]:
            power = row["directional_minus_linear_rms"]**2+row["deposited_minus_directional_rms"]**2
            np.testing.assert_allclose(row["change_rms"]**2,power+row["twice_cross"],rtol=1.e-10)

class GasRestriction(unittest.TestCase):
    def test_correlated_and_uniform_flow(self):
        fields = {n:{name:np.zeros((n,)*3) for name in ic.GAS} for n in (16,32)}
        sign = 2*(np.indices((32,)*3)[2]%2)-1
        fields[32]["deltab"] = .5*sign
        fields[32]["velbx"] = -2.*sign
        for n in fields:
            fields[n]["velby"].fill(3.)
        # Half the children have three times the density of the others.
        # Their mass-weighted mean x speed is -1 and the variance is 3.
        report = ic.gas_restriction(fields)
        for key,count in (("refined",64),("unrefined",4032)):
            row = report[key]
            self.assertEqual(row["cells"],count)
            self.assertEqual(row["density_weighted_minus_volume_velocity_rms_kms"],1.)
            self.assertEqual(row["internal_velocity_variance_kms2"],3.)
            self.assertEqual(row["delta_mass_box_fraction"],0.)
            self.assertEqual(row["rounding_flux_over_density_rms_kms"],0.)
            self.assertEqual(row["delta_momentum_per_box_gas_mass_kms"],[-count/4096,0.,0.])
        fields[32]["velbx"].fill(0.)
        fields[16]["velby"] += 2**-22
        row = ic.gas_restriction(fields)["refined"]
        self.assertEqual(row["density_weighted_minus_volume_velocity_rms_kms"],0.)
        self.assertEqual(row["internal_velocity_variance_kms2"],0.)
        self.assertEqual(row["rounding_flux_over_density_rms_kms"],2**-22)
