import os
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np

import check_qumond_parent_step as p


class Parent(unittest.TestCase):
    def test_filter(self):
        z,y,x = np.indices((64,)*3)
        mode = lambda i,j,k:np.sin(2*np.pi*(i*x+j*y+k*z)/64+.12)
        keep = mode(-2,3,5)+mode(7,0,0)
        levels = p.restrict(keep+mode(6,5,0)+mode(0,-8,0)+1.)
        for level,field in levels.items():
            n = 2**level
            ref = keep.reshape(n,64//n,n,64//n,n,64//n).mean(axis=(1,3,5))
            np.testing.assert_allclose(field,ref,atol=4.e-15)
        with self.assertRaises(ValueError):
            p.restrict(keep,8)

    def test_inputs_and_leaf_check(self):
        with TemporaryDirectory() as tmp:
            old = Path.cwd()
            try:
                os.chdir(tmp)
                Path("normalization.json").write_text('{"reference":{"force_pnorm":4},"qumond_baryon_only_gr":{"music_pnorm":1,"vfact_scale":3}}')
                z,y,x = np.indices((32,)*3)
                a = .01*np.sin(2*np.pi*(x+2*y+3*z)/32)
                read = p.read
                with patch.object(p,"read",side_effect=lambda path,n:a if n==256 else read(path,n)):
                    p.prepare(Path("synthetic"))
                np.testing.assert_allclose(read(Path("ic5/ic_velbz"),32),6*a,atol=5.e-9)
                leaf = []
                for level in (4,5):
                    n = 2**level
                    delta = read(Path(f"ic{level}/ic_deltab"),n).astype(float)
                    z,y,x = (np.indices((n,)*3)+.5)/n
                    center = np.maximum.reduce([abs(x-.5),abs(y-.5),abs(z-.5)])<.125
                    keep = center if level==5 else ~center
                    leaf.append(np.column_stack([np.zeros(keep.sum()),np.full(keep.sum(),level),
                                x[keep],y[keep],z[keep],np.full(keep.sum(),1/n),
                                (1+delta[keep])*p.OMEGA/float(np.float32(p.OMEGA))]))
                init = np.vstack(leaf)
                self.assertEqual(len(init),4544)
                self.assertEqual(p.initial(init),.14497661590576172*256)
                with self.assertRaises(AssertionError):
                    p.initial(init[1:])
                init[0,6] += .01
                with self.assertRaises(AssertionError):
                    p.initial(init)
                for name in ("newtonian","qumond"):
                    text = p.namelist(name)
                    self.assertIn("g_ext_mond=0.,0.,0.",text)
                    self.assertNotIn("ic3",text)
                    self.assertEqual(text.replace("use_mond=.true.","use_mond=.false."),p.namelist("newtonian"))
            finally:
                os.chdir(old)

    def test_velocity_units_axes_and_alignment(self):
        state = np.array([[19,4,2.5/16,3.5/16,4.5/16,1/16,.9],
                          [8,5,11.5/32,9.5/32,7.5/32,1/32,1.2]])
        def field(path,n):
            component = "xyz".index(path.name[-1])
            z,y,x = np.indices((n,)*3)
            return (1000*(component+1)+100*x-10*y+z).astype("<f4")
        kms = np.array([[1174.,2174.,3174.],[2017.,3017.,4017.]])
        unit = float(np.float32(67.36))*float(np.float32(25/.6736))/float(np.float32(.02))
        gas = np.column_stack((state[:,:2],state[:,6],state[:,6,None]*kms/unit))
        with patch.object(p,"read",side_effect=field):
            result = p.initial_velocity(state,gas[::-1])
            self.assertEqual(result["levels"]["4"]["input_rms_kms"],kms[0].tolist())
            for bad in (gas[:,[0,1,2,5,4,3]],gas*[1,1,1,1,-1,1],gas*[1,1,1,.02,.02,.02]):
                with self.assertRaises(AssertionError):
                    p.initial_velocity(state,bad)
            with self.assertRaises(ValueError):
                p.initial_velocity(state,gas[[0,0]])
