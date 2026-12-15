from pathlib import Path
import tempfile
import unittest

import numpy as np
from paired_parent_ic import store
from paired_step_inventory import initial_gas_pair,settings,verify


class Inventory(unittest.TestCase):
    def test_mass64(self):
        from paired_step_inventory import mass64
        cold=0.843486669279179
        ordinary=cold-2.83e-12
        valid=f'RAR_CDM_EXACT_V2 paired_end 59 258048 32768 32714 32714 0 0 {cold} {ordinary}'
        self.assertEqual(mass64(valid,119,cold,ordinary),(32714,cold,0))
        retired=f'RAR_CDM_EXACT_V2 paired_begin 1 258048 32768 32724 32724 5 2 {cold} {ordinary}'
        self.assertEqual(mass64(retired,2,cold,ordinary),(32724,cold,2))
        with self.assertRaises(ValueError):
            mass64(retired.replace('32724 32724 5 2','32724 32724 5 -1'),2,cold,ordinary)
        with self.assertRaises(ValueError):
            mass64(f'RAR_CDM_EXACT_V2 paired_begin 0 258048 32768 0 0 0 1 {cold} {ordinary}',0,cold,ordinary)
        for row in (valid.replace('32714 0 0 ','32714 0 1 '),valid.replace('32714 32714','32714 32713'),
                    valid.replace('32714 0 ','32714 1 '), valid.replace('258048','258047'), valid.replace('paired_end','paired_begin'),
                    valid.replace('59 ','58 '), valid.replace(str(cold),str(ordinary))):
            with self.assertRaises((ValueError,AssertionError)):
                mass64(row,119,cold,ordinary)
        with self.assertRaises(AssertionError):
            mass64(valid,119,cold,cold)
        with self.assertRaises(ValueError):
            mass64(valid.replace(str(ordinary),'0.8'),119,cold,.8)

    def test_settings(self):
        template = (Path(__file__).resolve().parents[2]/"tests/qumond_cosmo_step.nml.in").read_text()
        q = settings(template,"qumond")
        self.assertEqual(settings(template,"newtonian"),q.replace("use_mond=.true.","use_mond=.false."))
        mixed = settings(template,"lcdm")
        self.assertIn(" pic=.true.",mixed)
        self.assertIn(" omega_b=0.049301698803901672",mixed)
        self.assertNotIn("ic3",mixed)
        with self.assertRaises(ValueError):
            settings(template+" aout=0.02\n","lcdm")

    def test_initial_and_endpoint(self):
        for branch,omega in (("lcdm",.315),("qumond",.0493017),("newtonian",.0493017)):
            with tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                for lev in (4,5):
                    path = root/f"ic{lev}"
                    path.mkdir()
                    n = 2**lev
                    mask = np.zeros((n,)*3)
                    if lev==4:
                        mask[6:10,6:10,6:10] = 1
                    store(path/"ic_refmap",mask,omega)
                    for key,value in zip(("deltab","velbx","velby","velbz"),(.125,1.,-2.,3.)):
                        store(path/("ic_"+key),np.full_like(mask,value),omega)
                fraction = float(np.float32(.0493017))/float(np.float32(omega))
                a = float(np.float32(.02))
                unit = float(np.float32(25/.6736))*float(np.float32(67.36))/a
                mass = 1.125*fraction
                def row(label,step,epoch,count=4544,sign=1,visits=None):
                    values = [mass,sign*mass/unit,-2*mass/unit,3*mass/unit,1]+[0]*13
                    values += [count,4544 if branch=="lcdm" else 0,1-fraction]+[0]*9
                    values[26]=(512 if branch=="lcdm" and epoch!=a else 0) if visits is None else visits
                    return f"RAR_GLOBAL_INVENTORY_V1paired_{label} {step} {epoch} 18\n"+" ".join(map(str,values))+"\n"
                rest = row("end",0,.021)+row("begin",1,.021)+"Run completed"
                out = verify(row("begin",0,a)+rest,root,branch)
                np.testing.assert_allclose(out["relative_gas_mass_change"],0,atol=1.e-13)
                for visits in (1,511,513):
                    with self.assertRaises(ValueError):
                        verify(row("begin",0,a)+row("end",0,.021,visits=visits)
                               +row("begin",1,.021)+"Run completed",root,branch)
                for bad in ("",row("begin",0,a,count=4608),row("begin",0,a,sign=-1)):
                    with self.assertRaises(ValueError):
                        verify(bad+rest,root,branch)

    def test_shared_source_permutation(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            blocks = []
            for lev in (4,5):
                path = root/f"ic{lev}"
                path.mkdir()
                size = 2**lev
                z,y,x = np.indices((size,)*3)
                delta = (x+3*y+7*z)/2048
                region = np.zeros_like(delta,dtype=bool)
                lo,hi = 3*size//8,5*size//8
                region[lo:hi,lo:hi,lo:hi] = True
                zero = np.zeros_like(delta)
                store(path/"ic_refmap",region if lev==4 else zero,.0493017)
                store(path/"ic_deltab",delta,.0493017)
                for axis in "xyz":
                    store(path/("ic_velb"+axis),zero,.0493017)
                use = region if lev==5 else ~region
                rows = np.zeros((use.sum(),13))
                rows[:,1] = lev
                rows[:,2:5] = (np.column_stack([x[use],y[use],z[use]])+.5)/size
                rows[:,6] = 1+delta[use]
                blocks.append(rows)
            q = np.vstack(blocks)
            np.random.default_rng(31).shuffle(q)
            n = q.copy()
            q[:,8] = 1
            check = initial_gas_pair(root,q,n)
            self.assertEqual(check["density_by_level"]["5"]["leaves"],512)
            n[0,7] += 1.e-8
            with self.assertRaises(AssertionError):
                initial_gas_pair(root,q,n)
            q[:,[2,4]] = q[:,[4,2]]
            with self.assertRaisesRegex(AssertionError,"differs from GRAFIC"):
                initial_gas_pair(root,q,q.copy())
