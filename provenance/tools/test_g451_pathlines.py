import unittest
import numpy as np

from g451_pathlines import backtrace, interpolate, make_mesh, neighbor_map, stats, trace


class Paths(unittest.TestCase):
    def setUp(self):
        self.xyz = np.array([[0,0,0],[1,0,0]])
        self.lookup,self.near = neighbor_map(self.xyz)
        z,y,x = np.indices((16,)*3,dtype=float)
        self.x = x+16*self.xyz[:,0,None,None,None]
        self.y = np.broadcast_to(y,self.x.shape)
        self.z = np.broadcast_to(z,self.x.shape)

    def mesh(self,density,vx,vy=0,vz=0):
        data = np.array([np.broadcast_to(a,self.x.shape) for a in (density,vx,vy,vz)])
        return make_mesh(dict(gas=data.astype(float),h=1.,dx=1.),self.near,np.ones(2,bool))

    def test_translation_crosses_parent(self):
        rho = 50.+self.x+2*self.y-.5*self.z
        velocity = [3,-1,0]
        fields = [self.mesh(rho-.5*t,*velocity) for t in (0,1)]
        key = np.array([4096+256*3+16*7])
        path = trace(fields,self.lookup,self.xyz,key,.5)
        np.testing.assert_allclose(path,[[0,0,np.sqrt(2.5)]*2],atol=1.e-13)
        self.assertLess(fields[1][key[0],4],fields[0][key[0],4])

    def test_time_varying_flow(self):
        # dx/d ln a goes from zero to two. The displacement is one.
        meshes = [self.mesh(30+self.x,0),self.mesh(29+self.x,2)]
        key = np.array([4096+256*2+16*8+1])
        path = trace(meshes,self.lookup,self.xyz,key,1.)
        np.testing.assert_allclose(path,[[0,0,1]*2],atol=1.e-13)

    def test_contraction_and_hubble_dilution(self):
        for rate in (.6,4.2):
            v = -rate*(self.x-15)
            fields = [self.mesh(np.exp(.1*rate*t),v) for t in (0,1)]
            key = np.array([256*5+16*6+15,256*8+16*8+13])
            path = trace(fields,self.lookup,self.xyz,key,.1)
            np.testing.assert_allclose(path[:,[0,1,3,4]],.1*rate,atol=1.e-13)
            out = stats(np.full(2,.1*rate),path,.1,np.ones(2))
            self.assertEqual(out["proper_gain_both_steps_and_continuity"],2 if rate>3 else 0)
            expected = 2*np.expm1(.1*rate)
            self.assertLess(abs(path[1,5]-expected),abs(path[1,2]-expected))

    def test_missing_and_periodic(self):
        a = np.ones((8192,5))
        a[4096:] = 2
        probe = np.array([[15.5,0,0],[31,0,0],[31.1,0,0],[-.1,0,0],[np.nan,1,1]])
        got = interpolate(a,self.lookup,probe)
        np.testing.assert_allclose(got[:2,0],[1.5,2])
        self.assertTrue(np.isnan(got[2:]).all())
        self.lookup[255,0,0] = 1
        np.testing.assert_allclose(interpolate(a,self.lookup,probe[3:4]),1.1)

    def test_missing_predictor(self):
        meshes = [self.mesh(1,0),self.mesh(1,4)]
        x = np.array([[2,5,5]])
        got = backtrace(meshes,self.lookup,x,np.array([[4.,0,0,0,1]]),1.,1)
        self.assertFalse(np.isfinite(got).all())
        with self.assertRaises(ValueError):
            stats(np.zeros(1),np.column_stack([got,got]),1.,np.ones(1))

    def test_direction_and_weight(self):
        path = np.array([[4.,4.,0.]*2,[-1.,-1.,0.]*2,[4.,2.,0.]*2])
        row = stats(np.array([-1.,1.,1.]),path,1.,np.array([2.,3.,1.]))
        self.assertEqual(row["material_proper_density_gain"],2)
        self.assertEqual(row["proper_gain_both_steps_and_continuity"],1)
        self.assertEqual(row["opposite_sign_supported_by_continuity"],2)
        self.assertEqual(row["fixed_gain_material_loss"],1)
        self.assertEqual(row["fixed_loss_material_gain"],1)
        self.assertEqual(row["proper_gain_mass_fraction"],.5)
