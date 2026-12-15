"""Replay the balance path with manufactured harmonic fields in a clean runner directory."""
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import unittest


def synthetic():
    from unittest.mock import patch
    import numpy as np
    import ddo154_vertical as v
    import ddo154_column as col
    from ngc2403_fr02_periodic_boxes import KPC_CM,ring_speeds

    table = np.zeros((26,12))
    table[:,0] = np.arange(15,391,15)
    table[:,[2,3,4,8,9]] = [30.,1.,6.,8.,.5]
    r = table[7:20:2,0]*4040*np.pi/648000
    gas = np.array([[0.,5.],[.15,4.]])
    anchor = dict(dmo_m200c_msun=1.e10,r200c_kpc=45.,c200c=10.,
                  stellar_offset_dex=0.,concentration_offset_dex=0.)
    anchors = {"test":[anchor]}
    cov = {"diagonal":np.eye(7)*.001,"correlated":np.eye(7)*.001+.0002}
    obs = {name:dict(speed_kms=30.+r*f,cov_dex2={k:a.tolist() for k,a in cov.items()})
           for name,f in (("rotation_fixed_cov",1.),("circular",1.2))}
    # Two independent contrasts annihilate a quadratic in log radius.
    weights = np.linalg.qr(np.vander(np.log10(r),3),mode="complete")[0][:,3:5].T
    profile = dict(settings=[],weights=weights.tolist(),observations=obs,scored_indices=list(range(7)))
    discs,archive = [],[]
    grids = ((32,64),(33,66),(34,68),(35,70))
    for h in (.2,.65):
        discs.append(dict(gas_exp_scaleheight_code=h/64,unit_length_cm=64*KPC_CM,gas_taper_start_code=.14))
        for box,mesh in grids:
            for label,radii in v.TRIPLETS.items():
                archive.append(dict(gas_height_kpc=h,box_kpc=box,mesh=mesh,triplet=label,
                                    baryon_kms=4*radii,qumond_kms=6*radii))
            nfw = np.sqrt((4*r)**2+col.halo_v2(r,np.array([0.]),anchor)[:,0])
            scores = {}
            for key,row in obs.items():
                ds = [col.distances(speed,row) for speed in (6*r,nfw)]
                scores[key] = {"test":{label:dict(free_scale=dict(qumond=ds[0][label],nominal_nfw=ds[1][label]))
                                       for label in cov}}
            profile["settings"].append(dict(height_kpc=h,box_kpc=box,mesh=mesh,
                                             baryon_kms=4*r,qumond_kms=6*r,scores=scores))

    def harmonic(stars,gas,disc,ml,n,radii,time,workers,*,dx,sample_field):
        unit = disc["unit_length_cm"]/time/1.e5
        x,y,z = (np.indices((n,)*3)+.5)*dx*64
        speeds = []
        for frequency in (4.,6.):
            phi = .5*(frequency/unit)**2*(x*x+y*y+z*z)
            speed = ring_speeds(phi,radii,disc["unit_length_cm"],time,dx=dx)
            speeds.append(speed)
            sample_field(phi,speed)
        return None,*speeds

    with patch.object(v,"GRIDS",grids),patch.object(v,"solve_disc",harmonic):
        result = v.analyze(table,archive,discs,anchors,None,gas,profile,True)
    with open("vertical.json","x") as stream:
        json.dump(result,stream,allow_nan=False)
    saved = json.loads(Path("vertical.json").read_text())
    v.verify_balance(saved,table,grids)
    from ddo154_observed_sphere import from_columns
    observed = from_columns(saved,table,gas,grids)
    with open("observed_sphere.json","x") as stream:
        json.dump(observed,stream,allow_nan=False)
    saved["common_projection"]["both"]["scores"]["qumond"][0] += .1
    with unittest.TestCase().assertRaises(AssertionError):
        v.verify_balance(saved,table,grids)


class Staged(unittest.TestCase):
    def test_nonzero_score_replay(self):
        import numpy as np
        from ddo154_vertical import verify_balance

        table = np.zeros((26,12))
        table[:,[2,3,8,9]] = [10.,1.,4.,.5]
        grids = [(64,256)]
        cases,groups = [],{}
        for h in (.2,.65):
            q = dict(gravity_v2=[100.]*21,required_dispersion2=[16.]*21)
            b = dict(gravity_v2=[80.]*21,required_dispersion2=[8.]*21)
            balance = dict(profiles=dict(qumond=q),baryons=b,joint_support=dict(qumond=dict(inclination_deg=45.)))
            cases.append(dict(height_kpc=h,box_kpc=64,mesh=256,balance=balance))
        for key,heights in (("0.2",[.2]),("0.65",[.65]),("both",[.2,.65])):
            n = len(heights)
            groups[key] = dict(settings=[[h,64,256] for h in heights],frozen=[{}]*n,
                               rotation_weights=[.02]+[0.]*20,width_weights=[.025]+[0.]*20,
                               scores=dict(qumond=[2.2]*n,baryons=[1.7]*n),lower=.5,midpoint=1.95,
                               observed_interval=[.02*81+.025*3.5**2,.02*121+.025*4.5**2])
        from ddo154_balance import interval_decision, precision_ranges
        for group in groups.values():
            group["interval_test"] = interval_decision(group["scores"],group["observed_interval"])
            group["precision"] = precision_ranges(group["scores"],
                np.r_[group["rotation_weights"],group["width_weights"]],
                np.r_[table[3:24,2],table[3:24,8]],np.r_[table[3:24,3],table[3:24,9]])
        report = dict(settings=cases,common_projection=groups)
        verify_balance(report,table,grids)
        cases[1]["balance"]["baryons"]["required_dispersion2"][0] *= 2.
        with self.assertRaises(AssertionError):
            verify_balance(report,table,grids)

    def test_isolated_balance(self):
        tools = Path(__file__).resolve().parent
        script = (tools/"ddo154_vertical.sbatch").read_text()
        base = re.search(r"^for name in (ddo154_reference_grid .+?); do",script,re.M)[1].split()
        extra = re.findall(r'git .*?show "\$revision:provenance/tools/(\w+).py" >',script)
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for module in [*base,*extra]:
                file = module+".py"
                (root/file).write_bytes((tools/file).read_bytes())
            (root/"fixture.py").write_bytes(Path(__file__).read_bytes())
            subprocess.run([sys.executable,"-B","-c","from fixture import synthetic; synthetic()"],cwd=root,timeout=40,check=True,
                           env=dict(os.environ,PYTHONPATH="",OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",
                                    MPLCONFIGDIR=str(root/"mpl")))
            data = json.loads((root/"vertical.json").read_text())
            self.assertEqual(len(data["settings"]),8)
            fits = json.loads((root/"observed_sphere.json").read_text())
            self.assertEqual(len(fits["settings"]),8)
            for case in fits["settings"]:
                self.assertGreater(case["ball_count"],21)
                for mode in ("isotropic","variable_ratio"):
                    profile = case[mode]
                    self.assertEqual(len(profile["window_weights"]),14)
                    self.assertEqual(len(profile["native_weights"]),42)
                    self.assertLess(profile["max_window_residual_v2"],1.e-6)
            self.assertEqual(len(data["common_projection"]["both"]["settings"]),8)
            self.assertIsNone(data["common_projection"]["both"]["midpoint"])
            for case in data["settings"]:
                self.assertLess(case["balance"]["spherical_support"]["upper"],1.e-6)


if __name__=="__main__":
    unittest.main()
