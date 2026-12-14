import unittest
import numpy as np
from ddo52_continuity import modes, constrained_minimum, polar_gas
from ddo52_octant_beam import measure


class Continuity(unittest.TestCase):
    def test_flux_and_rotating_pattern(self):
        r = np.linspace(1,5,81)
        phi = np.arange(64)*np.pi/32
        gas = (1+.15*np.sin(3*phi))*r[:,None]
        vc = 20+2*np.cos(3*phi)+0*r[:,None]
        u,v,c = modes(r,phi,gas,vc,[1.,3.,5.])
        np.testing.assert_allclose(c,-.15j,atol=1.e-14)
        x = np.arange(1.,9.)
        derivative = np.gradient(r**2*(u@x),r,edge_order=2)
        np.testing.assert_allclose(derivative+3j*r*(v@x+2+(20-r*x[1])*c),0.,atol=2e-12)

    def test_minimum(self):
        speed = np.column_stack([[1.,2.,0.],np.eye(3)])
        bend = np.array([0.,1.,1.,0.])
        x = constrained_minimum(speed,bend,1.)
        np.testing.assert_allclose(x,[1.,1.,0.,0.],atol=1e-14)
        with self.assertRaises(ValueError):
            constrained_minimum(speed,0*bend,1.)

    def test_map_beam(self):
        y,x = (np.indices((256,256))-127.5)*.125
        gas = 1+.17*np.sin(3*np.arctan2(y,x))
        self.assertGreater(polar_gas(gas,np.array([2.]),np.array([np.pi/6]))[0,0],1.16)
        a = np.arange(1,53)*4.5
        g = np.full((52,64),1e-11)
        q = 2*g*(1+.08*np.cos(3*np.arange(64)*np.pi/32))
        result = measure(a,a*.05,g,q,g[:,0],dict(inclination_deg=55.1,pa_deg=6.5),
                        dict(beam_arcsec=[11.76084,7.14528],beam_pa_deg=72.92),1,0.,3.5,gas_map=gas)
        self.assertNotIn("qumond_minus_halo_kms",result)
        self.assertAlmostEqual(result["continuity"]["residual_bend_kms"],0.)
        self.assertGreater(result["continuity"]["knot_rms_kms"],0.)
        paired = result["continuity"]["paired"]
        self.assertAlmostEqual(paired["residual_bend_kms"],0.)
        self.assertAlmostEqual(paired["joint_rms_kms"]**2,
            .5*sum(paired[k]["knot_rms_kms"]**2 for k in ("nfw","qumond")))
        self.assertLessEqual(paired["centroid_fit"]["rank"],6)
        self.assertLessEqual(paired["centroid_fit"]["residual_rms_kms"],
                             np.std(paired["residual_centroids_kms"])+1e-10)

    def test_common_speed_cancels_and_third_mode_disappears(self):
        from scipy.sparse import eye
        from ddo52_continuity import measure_flow
        r = np.array([1.,2.,3.])
        theta = np.arange(8)*np.pi/4
        inc = .7
        gas = np.broadcast_to(1+.15*np.cos(3*theta),(3,8))
        halo = np.full_like(gas,12.)
        q = halo+np.outer([1.,-2.,4.],np.cos(3*theta))
        t = np.log(2)/np.log(3)
        coeff = np.kron([t-1,1.,-t],(-1.)**np.arange(8)/8)
        def run(nfw,qumond):
            target = ((qumond-nfw)*np.sin(inc)*np.cos(theta)).ravel()
            return measure_flow(r,theta,gas,nfw,r,inc,eye(24,format="csr"),
                                coeff,target,qumond=qumond)["paired"]
        row = run(halo,q)
        self.assertAlmostEqual(row["centroid_fit"]["residual_rms_kms"],0.)
        # A common solid-body addition shifts the optimum Omega by the same amount.
        shift = 5*r[:,None]
        moved = run(halo+shift,q+shift)
        self.assertAlmostEqual(moved["pattern_kms_per_kpc"]-row["pattern_kms_per_kpc"],5.)
        self.assertAlmostEqual(row["joint_rms_kms"],moved["joint_rms_kms"])
        # A uniform circular speed offset leaves an odd projected signal.
        odd = run(halo,q+3.)
        self.assertAlmostEqual(odd["residual_bend_kms"],0.)
        # Continuity also adds an even term from the density contrast times
        # the changed mean circular speed. Verify both orthogonal parts.
        residual = np.reshape(odd["centroid_fit"]["residual_centroids_kms"],(3,8))
        np.testing.assert_allclose((residual[:,:4]-residual[:,4:])/2,
            np.broadcast_to(3*np.sin(inc)*np.cos(theta[:4]),(3,4)),atol=1.e-12)
        even = odd["antipodal_fit"]["residual_rms_kms"]
        self.assertGreater(even,0.)
        self.assertAlmostEqual(odd["centroid_fit"]["residual_rms_kms"]**2,
                               (3*np.sin(inc))**2/2+even**2)
        reverse = run(q+3.,halo)
        self.assertAlmostEqual(reverse["joint_rms_kms"],odd["joint_rms_kms"])
        np.testing.assert_allclose(reverse["residual_centroids_kms"],
            -np.array(odd["residual_centroids_kms"]),atol=1e-11)

    def test_hermite_embeds_quadratic_and_its_derivative(self):
        knots = np.array([1.,2.2,3.])
        r = np.linspace(.5,3.7,22)
        theta = np.arange(32)*np.pi/16
        gas = (1+.12*np.cos(3*theta))*r[:,None]
        circular = np.full_like(gas,23.)
        a,b,_ = modes(r,theta,gas,circular,knots)
        u,v,_ = modes(r,theta,gas,circular,knots,hermite=True)
        x = np.arange(1.,9.)
        parts = []
        for values in x[2:].reshape(2,3):
            p = np.polyfit(knots,values,2)
            parts.extend([*values,*np.polyval(np.polyder(p),knots)])
        h = np.r_[x[:2],parts]
        np.testing.assert_allclose(a@x,u@h,atol=1e-12)
        np.testing.assert_allclose(b@x,v@h,atol=1e-12)

    def test_hermite_point_null_space(self):
        from scipy.sparse import eye
        from ddo52_continuity import measure_flow
        r = np.array([1.,2.,3.])
        theta = np.arange(8)*np.pi/4
        inc = .74
        gas = (1+.12*np.sin(3*theta))*r[:,None]
        circular = np.full_like(gas,35.)
        t = np.log(2.)/np.log(3.)
        weights = np.kron([t-1,1.,-t],(-1.)**np.arange(8)/8)
        rng = np.random.default_rng(712)
        # A separate zero-mean even pattern at each ring, including cos(4 theta).
        half = rng.normal(size=(3,4))
        target = np.tile(half-half.mean(axis=1,keepdims=True),(1,2)).ravel()
        out = measure_flow(r,theta,gas,circular,r,inc,eye(24,format="csr"),weights,
                           target,qumond=circular)
        flex = out["paired_hermite"]
        self.assertIsNone(flex["pattern_kms_per_kpc"])
        self.assertEqual(flex["antipodal_fit"]["rank"],9)
        self.assertAlmostEqual(flex["centroid_fit"]["residual_rms_kms"],0.)
        self.assertGreater(out["paired"]["centroid_fit"]["residual_rms_kms"],.01)
        self.assertAlmostEqual(flex["residual_bend_kms"],0.)
        # Cauchy-Schwarz for the cos(4 theta) row, with equal model penalty.
        expected = abs(weights@target)/(2*np.sin(inc)*np.sqrt(3)*np.linalg.norm([t-1,1.,-t]))
        self.assertAlmostEqual(flex["joint_rms_kms"],expected)
        symmetric = measure_flow(r,theta,np.ones_like(gas),circular,r,inc,
            eye(24,format="csr"),weights,target,qumond=circular)
        self.assertIsNone(symmetric["paired"]["pattern_kms_per_kpc"])
        self.assertIsNone(symmetric["pattern_kms_per_kpc"])
        self.assertAlmostEqual(symmetric["paired_hermite"]["joint_rms_kms"],expected)

    def test_three_ring_streaming_cost(self):
        from scipy.sparse import eye
        from ddo52_continuity import measure_flow
        r = np.array([1.,2.,3.])
        theta = np.arange(8)*np.pi/4
        inc = .82
        gas = np.ones((3,8))
        circular = 30*gas
        t = np.log(2)/np.log(3)
        sign = (-1.)**np.arange(8)
        coeff = np.kron([t-1,1.,-t],sign/8)
        # A constant alternating amplitude has exactly zero radial bend.
        # Different ring offsets should have no effect on either shape fit.
        target = (sign[None,:]+np.array([[11.],[-3.],[8.]])).ravel()
        def fits(y):
            return measure_flow(r,theta,gas,circular,r,inc,eye(24,format="csr"),
                                coeff,y,qumond=circular)["paired_hermite"]
        row = fits(target)
        self.assertAlmostEqual(row["joint_rms_kms"],0.)
        for name,rank in (("alternating",3),("even_shape",9)):
            item = row["ring_fits"][name]
            self.assertEqual(item["rank"],rank)
            self.assertAlmostEqual(item["max_abs_residual_kms"],0.)
            self.assertAlmostEqual(item["differential_knot_rms_kms"],1/np.sin(inc))
            self.assertAlmostEqual(item["joint_knot_rms_kms"],.5/np.sin(inc))
        shaped = fits(target+np.tile(np.cos(2*theta),3))["ring_fits"]
        self.assertAlmostEqual(shaped["alternating"]["differential_knot_rms_kms"],1/np.sin(inc))
        self.assertAlmostEqual(shaped["even_shape"]["differential_knot_rms_kms"],np.sqrt(2)/np.sin(inc))
