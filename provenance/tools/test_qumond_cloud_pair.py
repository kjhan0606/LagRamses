from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from qumond_cloud_pair import IC, DT, STEPS, compare, geometry, main
from rar_native_particles import audit


class MovingPair(unittest.TestCase):
    def test_inputs(self):
        with TemporaryDirectory() as folder:
            root = Path(folder)
            main(root,True)
            for level in (4,5):
                for model in ("newtonian","qumond"):
                    case = root/f"L{level}_{model}"
                    np.testing.assert_array_equal(np.loadtxt(case/"ic/ic_part"),IC)
                    settings = (case/"effective.nml").read_text().split()
                    for item in ("noutput=1","aout=1.1","tout=1.0d100","foutput=1000000000",
                                 "fbackup=1000000000","nstepmax=4",f"levelmin={level}",
                                 f"levelmax={level+1}",f"void_refine_min_level={level+1}",
                                 "use_mond=.true." if model=="qumond" else "use_mond=.false."):
                        self.assertIn(item,settings)
                    h = 2.**(-level-1)
                    xyz = np.arange(.3125+h/2,.6875,h)
                    x = np.array(np.meshgrid(xyz,xyz,xyz)).reshape(3,-1).T
                    leaf = np.zeros((len(x),6))
                    leaf[:,1],leaf[:,2:5],leaf[:,5] = level+1,x,h
                    geometry(leaf,level)
                    leaf[0,2] = .1
                    with self.assertRaises(ValueError):
                        geometry(leaf,level)
            with self.assertRaises(FileExistsError):
                main(root,True)

    def test_confined_kicks(self):
        with TemporaryDirectory() as folder:
            case = Path(folder)
            (case/"ic").mkdir()
            np.savetxt(case/"ic/ic_part",IC)
            leaf = np.zeros((1,13))
            leaf[0,1:6] = [0,.5,.5,.5,1.]
            leaf[0,10] = .25
            ids = np.array([[1,1,0,.002],[2,2,0,.002]])
            x,v = IC[:,:3]+.5,IC[:,3:6]
            a = np.tile([.25,0.,0.],(2,1))
            for k in range(STEPS+1):
                np.savetxt(case/f"particles_epoch_{k:05d}.tsv",np.c_[ids,x,v if not k else half,a],
                           header="cloud_width 0.03125 diagnostic")
                if k==STEPS:
                    break
                half = v+DT*a/2
                next_x = x+DT*half
                next_v = half+DT*a/2
                np.savetxt(case/f"particle_step_{k:05d}.tsv",
                           np.c_[ids,[DT,DT],x,v,a,half,next_x,a,next_v])
                x,v = next_x,next_v
            args = case,[leaf]*(STEPS+1),STEPS,DT
            _,_,_,end = audit(*args,confined_probe=True)
            np.testing.assert_array_equal(end,np.c_[x,v])
            with self.assertRaises(FileNotFoundError):
                audit(*args)
            (case/"output_00001").mkdir()
            with self.assertRaisesRegex(ValueError,"snapshot"):
                audit(*args,confined_probe=True)

    def test_signed_difference(self):
        def record(x):
            return dict(trajectory=[dict(relative_inward_acceleration=x,separation=10-x)],
                        final_relative_velocity=[-x,x,0.])
        r = compare(dict(L4_qumond=record(3),L4_newtonian=record(1),
                         L5_qumond=record(5),L5_newtonian=record(2)))
        self.assertEqual(r["change_in_gravity_gap"],[1,-1,-1,1,0])
