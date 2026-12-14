from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np
from scipy.io import FortranFile

import lcdm_g434_mode_pairs as pairs


class ModeTest(unittest.TestCase):
    def test_unit_power_wrong_sign(self):
        a = np.array([1j,3-2j])
        result = pairs.metrics(-a,a,np.array([1.,2.]))
        self.assertAlmostEqual(result["power_ratio"],1)
        self.assertAlmostEqual(result["gain"],-1)
        self.assertAlmostEqual(result["relative_rms"],2)

    def test_slip(self):
        a = np.array([1j,2.])
        old = dict(gas_velocity=a,cdm_velocity=a)
        first = dict(gas_velocity=1.,cdm_velocity=1.)
        result = pairs.predictions(old,first,dict(gas_velocity=.7,cdm_velocity=.8))
        np.testing.assert_allclose(result["relative_velocity"],-.1*a)

    def test_periodic_modes(self):
        with TemporaryDirectory() as tmp, patch.object(pairs,"N",8):
            folder = Path(tmp)/"ics/level_008"
            folder.mkdir(parents=True)
            z,y,x = np.indices((8,8,8))*2*np.pi/8
            values = {"ic_deltab":np.cos(x)}
            for name in ("ic_posc","ic_velc","ic_velb"):
                for axis,phase,factor in zip("xyz",(x,y,z),(1,2,3)):
                    values[name+axis] = -factor*np.sin(phase)
            for name,data in values.items():
                with FortranFile(folder/name,"w") as f:
                    f.write_record(np.array([8]*3,"<i4"),np.array(
                        [25/.6736/8,0,0,0,.02,.315,.685,67.36,.0493017],"<f4"))
                    for plane in data:
                        f.write_record(plane.astype("<f4"))
            select = ([0,0,1],[0,1,0],[1,0,0])
            result = pairs.fields(Path(tmp),49,select,np.eye(3))
            np.testing.assert_allclose(result["gas_density"],[.5,0,0],atol=1e-8)
            for name in ("cdm_density","gas_velocity","cdm_velocity"):
                np.testing.assert_allclose(result[name],[.5,1.,1.5],atol=1e-7)

    def test_music_column_units_and_sign(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root/"g434").mkdir()
            np.savetxt(root/"g434/input_powerspec.txt",[[k,4,9,16,25,1,1] for k in (1,4)])
            signs = dict(cdm_density=1,cdm_velocity=1,gas_density=1,gas_velocity=-1)
            amplitudes = pairs.music_amplitudes(root,np.array([2.]),signs,7.)
            for name,value in zip(signs,(2,21,4,-35)):
                self.assertAlmostEqual(amplitudes[name][0],value)
