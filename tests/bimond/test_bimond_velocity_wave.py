import json
import shutil
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from velocity_wave import A0_CODE, N, assess, check, initial, stage
from verify_bimond_two_sector import deposit, interpolate
from analyze_qumond_spherical_reference import discrete_reference, fourth_order_force, periodic_poisson


class Counterflow(unittest.TestCase):
    def test_velocity_to_density_and_force(self):
        records = initial()
        dt = .08
        position = records[:,:3]+.5+dt*records[:,3:6]
        density = [deposit(position[i::2],records[i::2,6],N) for i in (0,1)]
        relative, total = discrete_reference(density[0]-density[1],1/N,A0_CODE)
        forces = [fourth_order_force(periodic_poisson(d,1/N),1/N)+total-relative for d in density]
        check(1,dt,density,forces)
        with self.assertRaises(AssertionError):
            check(1,dt,density[::-1],forces)
        with self.assertRaisesRegex(ValueError,"relative"):
            check(1,dt,density,forces[::-1])
        with self.assertRaisesRegex(ValueError,"common"):
            check(1,dt,density,[relative/2,-relative/2])

    def test_staging_and_velocity_sign(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            folder = root/"tests/bimond"
            folder.mkdir(parents=True)
            shutil.copy(Path(__file__).with_name("source_template.nml"),folder)
            stage(root)
            case = root/"flow16"
            self.assertIn(" static=.false.",(case/"effective.nml").read_text())
            self.assertEqual(json.loads((root/"output_policy.json").read_text())["expected_dumps"],2)
            data = np.loadtxt(case/"ic_part")
            np.testing.assert_array_equal(data,initial())
            data[:,3] *= -1
            np.savetxt(case/"ic_part",data)
            with self.assertRaises(AssertionError):
                assess(root)

    def test_two_saved_drifts(self):
        import h5py
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            case = root/"flow16"
            case.mkdir()
            data = initial()
            np.savetxt(case/"ic_part",data)
            position = data[:,:3]+.5
            velocity = data[:,3:6].copy()
            parent = np.indices((N//2,)*3).reshape(3,-1).T
            child = np.indices((2,)*3).reshape(3,-1)[::-1].T
            ix = tuple((2*parent[:,None]+child).transpose(2,0,1))
            t = old = 0.
            for k,dt in enumerate((.08,.06),1):
                rho = [deposit(position[i::2],data[i::2,6],N) for i in (0,1)]
                rel, total = discrete_reference(rho[0]-rho[1],1/N,A0_CODE)
                directory = case/f"output_{k:05d}"
                directory.mkdir()
                t += dt
                with h5py.File(directory/f"data_{k:05d}.h5","w") as f:
                    f.create_group("header").attrs.update(levelmin=4,dtnew=[dt]*4,dtold=[old]*4,time=t)
                    gravity = f.create_group("gravity/level_4")
                    for i,prefix in enumerate(("f_","bimond_f_twin_")):
                        gravity["bimond_rho_"+("ordinary","twin")[i]] = rho[i][ix]
                        field = fourth_order_force(periodic_poisson(rho[i],1/N),1/N)+total-rel
                        for j in range(3):
                            gravity[prefix+str(j+1)] = field[j][ix]
                        velocity[i::2] += .5*(dt+old)*interpolate(position[i::2],field)
                    position = (position+dt*velocity)%1
                    old = dt
                    p = f.create_group("particles")
                    p["identity"] = np.arange(1,len(data)+1)
                    p["mass"],p["ptypep"] = data[:,6],data[:,7]
                    for j in range(3):
                        f[f"amr/level_4/xg_{j+1}"] = (2*parent[:,j]+1)/N
                        p[f"x_{j+1}"],p[f"v_{j+1}"] = position[:,j],velocity[:,j]
            assess(root)
            self.assertEqual(len(json.loads((root/"summary.json").read_text())["steps"]),2)
