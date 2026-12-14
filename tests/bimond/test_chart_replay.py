import copy
import json
import unittest

import numpy as np

from chart_replay import BASIS, ORDER, compare


def example():
    eye = np.eye(12)
    steps, samples = [], []
    state = eye.copy()
    for i,a in enumerate((.5,.7,.9)):
        if i:
            t = eye.copy()
            t[0,2] = -10*i
            t[1,3] = -10*i
            t[2,8] = 3
            t[3,9] = -2
            state = t @ state
            steps.append(dict(epoch=i,transition=t.tolist(),force_from_state=eye[2:4].tolist(),
                              scaled_row_errors=[0]*6))
        chart = dict(zip(ORDER[:4],state[:4].tolist()))
        force = dict(ordinary=state[2].tolist(),twin=state[3].tolist())
        force.update(ordinary_shift=force["ordinary"],twin_clock=force["twin"],twin_shift=[0]*12,twin_lapse=[0]*12)
        samples.append(dict(tau=i*.0005,scale_factor=a,ordinary_volume_chart=chart,mesh_acceleration=force))
    scope = dict(physical_transfer_functions=False,primordial_initial_modes=False)
    out = dict(status="compared",coordinates=ORDER[:4]+BASIS[4:],steps=steps,error_order=ORDER,**scope)
    return dict(basis=BASIS,k=10,cases=[dict(branch=b,samples=copy.deepcopy(samples),
                chart_transport=copy.deepcopy(out)) for b in (1,-1)],**scope)


class ChartReplay(unittest.TestCase):
    def test_changing_clock(self):
        result = compare(json.loads(json.dumps(example())))
        for case in result["cases"]:
            for step in case["steps"]:
                self.assertLess(step["max_abs_error_difference"],1.e-14)

    def test_no_reset_or_external_drive(self):
        data = example()
        s = data["cases"][0]["samples"][1]
        s["ordinary_volume_chart"]["ordinary_dz_dtau"][8] += 4
        s["mesh_acceleration"]["ordinary"][8] += 5
        mid,last = compare(data)["cases"][0]["steps"]
        self.assertGreater(mid["max_abs_error_difference"],.1)
        self.assertLess(last["max_abs_error_difference"],1.e-14)

    def test_signed_conversion(self):
        data = example()
        data["cases"][0]["chart_transport"]["steps"][0]["transition"][3][9] += 1
        mid,last = compare(data)["cases"][0]["steps"]
        self.assertAlmostEqual(last["count_error"][1][9],-20.)
        self.assertAlmostEqual(last["drift_error"][1][9],.9**2*10/(2*np.pi))
        self.assertAlmostEqual(last["acceleration_error"][1][9],.9**4*10/(2*np.pi))
        self.assertAlmostEqual(mid["count_error"][1][9],0.)

    def test_scope_and_rank(self):
        data = example()
        data["cases"][0]["chart_transport"] = dict(status="dependent_currents",epoch=0)
        self.assertEqual(compare(data)["cases"][0]["status"],"dependent_currents")
        data["cases"][1]["chart_transport"]["coordinates"][-1] = "invalid"
        with self.assertRaises(ValueError):
            compare(data)
        data = example()
        data["physical_transfer_functions"] = True
        with self.assertRaises(ValueError):
            compare(data)
