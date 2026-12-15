"""Exact discrete one-dimensional solutions in a small periodic cube."""
import json
from pathlib import Path
import tempfile
import unittest

import numpy as np

from compare_qumond_cosmo_stellar import H0, OMEGA, compare, decompose


def wave(amp,coeff,a0,external):
    # Integrate the 1D modified flux around the torus. No AMR stencil
    # reconstruction or multidimensional solver enters this reference.
    n = 8
    xyz = np.indices((n,)*3).reshape(3,-1).T
    x = xyz[:,0]
    pn = np.where(np.arange(n)%4<2,amp,-amp)
    slope = n*(np.roll(pn,-1)-pn)
    rho = n*(slope-np.roll(slope,1))/coeff
    if a0:
        acceleration = external[0]-slope
        mag = np.hypot(acceleration,external[1])
        correction = -(.5*np.sqrt(1+4*a0/np.where(mag>0,mag,1.))-.5)*acceleration
        slope = slope+correction-correction.mean()
        pq = np.r_[0.,np.cumsum(slope[:-1])/n]
        ph = n*(correction-np.roll(correction,1))/coeff
    else:
        pq,ph = pn,np.zeros(n)
    rows = np.zeros((len(x),13))
    rows[:,0] = np.arange(1,len(x)+1)
    rows[:,1] = 3
    rows[:,2:5] = (xyz+.5)/n
    rows[:,5] = 1./n
    rows[:,6:10] = np.column_stack((1+rho,pn,pq,ph))[x]
    rows[:,10] = -.5*(slope+np.roll(slope,1))[x]
    return rows


class PairedForces(unittest.TestCase):
    def test_external_direction_and_opposing_terms(self):
        ext = np.array([.004,.01,0.])
        n = wave(.002,1.,0.,None)
        q = wave(.001,1.,.04,ext)
        row,(total,fixed,moved) = decompose(n,q,1.,.04,ext,7.)
        np.testing.assert_allclose(moved,-.5*n[:,10:13]*7.,atol=1.e-15)
        np.testing.assert_allclose(fixed,(q[:,10:13]-.5*n[:,10:13])*7.,atol=1.e-15)
        np.testing.assert_allclose(total,fixed+moved,atol=1.e-15)
        split = row["fixed_mass_external_split"]
        factor = .5*(1+np.sqrt(1+4*.04/.016))
        isolated = (factor-1)*.5*n[:,10:13]*7.
        def rms(x):
            return np.sqrt(np.mean(np.sum(x*x,axis=1)))
        self.assertAlmostEqual(split["zero_field_minus_newtonian_rms_cm_s2"],rms(isolated))
        self.assertAlmostEqual(split["imposed_minus_zero_field_rms_cm_s2"],rms(fixed-isolated))
        self.assertLess(row["signed_inner_product_cm2_s4"],0.)
        self.assertLess(row["poisson_difference"]["residual_over_source"],1.e-12)
        with self.assertRaisesRegex(ValueError,"phantom"):
            decompose(n,q,1.,.04,-ext,7.)

    def write_cases(self,root):
        for mond,name in enumerate(("newtonian","qumond")):
            path = root/name
            path.mkdir()
            (path/"effective.nml").write_text("use_mond="+(".true." if mond else ".false."))
            (path/"run.log").write_text(
                "RAR_QUMOND_SSP_CLOCK_V1 0 -0.2 -0.1 .021 1 0.0001\n"
                "RAR_QUMOND_SSP_CLOCK_V1 1 -0.1 0.0 .022 1 0.0002\n"
                f"RAR_STELLAR_BIRTH_V1 0 3 {612 if mond else 1} 3 0 0 0.01 0 0 0 0 0 0\n"
                f"RAR_STELLAR_BIRTH_V1 1 3 {611 if mond else 1} 4 0 0 0.01 0 0 0 0 0 0\n")
            for i in range(5):
                step = (i+1)//2
                a = .02+.001*step
                coeff = 1.5*float(np.float32(OMEGA))*a
                a0 = mond*1.2e-8*3.08e24*a**3/(16*(float(np.float32(H0))*1.e5)**2)
                rows = wave(2.e-6 if mond and i>=2 else 1.e-6,coeff,a0,[0.,a0/2,0.])
                if mond:
                    rows = rows[::-1].copy()
                    rows[:,0] = np.arange(101,101+len(rows))
                header = (f"constants {coeff} {a0} 0 {a0/2} 0\n"
                          f"source_aexp {a}\nepoch {step} {-20+step}")
                np.savetxt(path/f"composite_epoch_{i:05d}_leaf.tsv",rows,header=header)

    def test_external_history(self):
        from prepare_qumond_cosmo_stellar import namelist, without_external
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            self.write_cases(root)
            z = root/"qumond_zero"
            z.mkdir()
            for name in ("newtonian","qumond","qumond_zero"):
                text = namelist(name!="newtonian")
                (root/name/"effective.nml").write_text(without_external(text) if name=="qumond_zero" else text)
            log = (root/"qumond/run.log").read_text()
            log = log.replace(" 612 3 "," 1 3 ").replace(" 611 4 "," 1 4 ")
            (z/"run.log").write_text(log)
            for i in range(5):
                step = (i+1)//2
                a = .02+.001*step
                coeff = 1.5*float(np.float32(OMEGA))*a
                a0 = 1.2e-8*3.08e24*a**3/(16*(float(np.float32(H0))*1.e5)**2)
                rows = wave(1.e-6,coeff,a0,[0.,0.,0.])
                header = (f"constants {coeff} {a0} 0 0 0\n"
                          f"source_aexp {a}\nepoch {step} {-20+step}")
                np.savetxt(z/f"composite_epoch_{i:05d}_leaf.tsv",rows,header=header)
            result = compare(root,2,zero=True)
            json.dumps(result,allow_nan=False)
            self.assertTrue(result["complete"])
            overlap = result["common_epochs"][2]["external_birth_overlap"]
            self.assertEqual(overlap["three_way_shared_mass_code"],.01)
            different = result["common_epochs"][-1]["external_birth_overlap"]
            self.assertEqual(different["imposed_minus_zero_mass_code"],0.)
            self.assertEqual(different["absolute_cell_mass_difference_code"],.02)
            self.assertEqual(different["imposed_only_cells"],1)
            self.assertEqual(different["zero_only_cells"],1)
            first,_,last,*_ = [v["external_history"] for v in result["common_epochs"]]
            self.assertLess(first["redistribution_at_zero_field_rms_cm_s2"],
                            first["instantaneous_rms_cm_s2"]*1.e-8)
            self.assertGreater(last["density_difference_rms_code"],0.)
            self.assertGreater(last["redistribution_at_zero_field_rms_cm_s2"],0.)
            (z/"run.log").write_text(log.replace("0.0002","0.0003"))
            partial = compare(root,2,zero=True)
            self.assertFalse(partial["complete"])
            self.assertEqual(partial["first_unmatched_step"],1)
            self.assertEqual(partial["unmatched_epoch"]["by_model"]["qumond_zero"]["clock"][-1],.0003)
            import sys, subprocess
            run = subprocess.run([sys.executable,"-B",str(Path(__file__).with_name(
                "compare_qumond_cosmo_stellar.py")),str(root),"2","--zero-field"],
                capture_output=True,text=True)
            self.assertNotEqual(run.returncode,0)
            self.assertIn("partial",run.stderr)
            self.assertEqual(len(json.loads(run.stdout)["common_epochs"]),3)
            (z/"effective.nml").write_text(namelist(True))
            with self.assertRaisesRegex(ValueError,"external vector"):
                compare(root,2,zero=True)

    def test_epochs_and_refresh(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            self.write_cases(root)
            result = compare(root,2)
            json.dumps(result,allow_nan=False)
            self.assertIsNone(result["first_unmatched_step"])
            initial,pre,post,_,last = result["common_epochs"]
            self.assertIsNone(initial["poisson_difference"]["residual_over_source"])
            self.assertEqual(initial["rms_cm_s2"]["newtonian_redistribution"],0.)
            self.assertEqual(pre["elapsed_myr"],post["elapsed_myr"])
            self.assertAlmostEqual(last["elapsed_myr"],.3)
            change = post["source_update_rms_change_cm_s2"]
            self.assertGreater(change["newtonian_redistribution"],0.)
            self.assertAlmostEqual(change["newtonian_redistribution"]/
                                   post["rms_cm_s2"]["newtonian_redistribution"],1.)
            self.assertEqual(last["source_update_rms_change_cm_s2"]["total"],0.)
            self.assertEqual(post["birth_overlap"]["common_cells"],1)
            self.assertEqual(post["birth_overlap"]["shared_mass_code"],.01)
            self.assertEqual(last["birth_overlap"]["common_cells"],0)
            self.assertEqual(last["birth_overlap"]["qumond_minus_newtonian_mass_code"],0.)
            self.assertEqual(last["birth_overlap"]["absolute_cell_mass_difference_code"],.02)
            log = root/"qumond/run.log"
            log.write_text(log.read_text().replace("0.0002","0.0003"))
            partial = compare(root,2)
            self.assertEqual(partial["first_unmatched_step"],1)
            self.assertEqual(len(partial["common_epochs"]),3)
            (root/"qumond/effective.nml").write_text("use_mond=.true.\n m_star=0.2")
            with self.assertRaisesRegex(ValueError,"gravity switch"):
                compare(root,2)
