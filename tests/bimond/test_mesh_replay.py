import json
import unittest

import numpy as np
from mesh_replay import compare


def sample(s):
    # a^2=1+2*tau, hence s=log(a) and ds/dtau=1/a^2.
    # Opposite cubic trajectories in z give an exact factor-four error ratio.
    a = np.exp(s)
    z,v,f = s**3,3*s**2,6*s
    def row(x):
        return [str(x)]*12
    k = 10.
    return dict(tau=str((a*a-1)/2),scale_factor=str(a),
                ordinary_volume_chart=dict(ordinary_count=row(-k*z),twin_count=row(k*z),
                    ordinary_dz_dtau=row(v/a**2),twin_dz_dtau=row(-v/a**2)),
                canonical_drift=dict(ordinary_factor=s,twin_factor=s,free=row(0),driven=row(-z),
                                     displacement=row(-z),chart_shift=row(0),common_clock_bias=row(0)),
                transport=dict(volume_ordinary_count=dict(integral=row(-k*z))),
                mesh_acceleration=dict(ordinary=row(f/a**4),ordinary_shift=row(f/a**4),
                    twin=row(-f/a**4),twin_clock=row(0),twin_shift=row(0),twin_lapse=row(-f/a**4)))


class ReplayTest(unittest.TestCase):
    def setUp(self):
        self.report = dict(physical_transfer_functions=False,primordial_initial_modes=False,
                           basis=list(range(12)),k=10,cases=[dict(branch=b,samples=[sample(s)
                           for s in (0.,.5,1.)]) for b in (1,-1)])

    def test_cubic(self):
        result = compare(json.loads(json.dumps(self.report)))
        for branch in result["cases"]:
            for n,label in enumerate(("one_step","two_steps")):
                e = branch[label]
                expected = np.array([1.,-1.])/4**n
                np.testing.assert_allclose(e["drift"],0,atol=1e-13)
                np.testing.assert_allclose(np.array(e["count"])[:,0],10*expected)
                np.testing.assert_allclose(np.array(e["offset"])[:,0],-expected/result["box_z"])

    def test_midpoint_force_and_clock(self):
        middle = self.report["cases"][0]["samples"][1]
        middle["scale_factor"] = "1"
        result = compare(self.report)["cases"][0]
        self.assertGreater(abs(result["two_steps"]["drift"][1][0]),1.)
        self.assertAlmostEqual(result["one_step"]["drift"][1][0],0.)
        middle["scale_factor"] = "0"
        with self.assertRaises(ValueError):
            compare(self.report)
