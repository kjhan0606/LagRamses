import unittest
import numpy as np
from analyze_qumond_spherical_reference import fourth_order_force
from ngc2403_vertical import sample
from ngc2403_vertical_grids import GRIDS, KPC_CM, rings, sensitivity


class VerticalGrids(unittest.TestCase):
    def test_sparse_against_full(self):
        for n,dx in [(12,1/24),(16,1/16)]:
            phi = np.random.default_rng(132).normal(size=(n,n,n))
            full = phi
            for axis in range(3):
                full = np.concatenate((np.flip(full,axis),full),axis=axis)
            length = 8*KPC_CM
            time = np.sqrt(length/100)
            s = np.array([1.06,2.14,3.89])
            z = [.5,1.]
            side = 2*n*dx
            meta = dict(unit_length_cm=side*length,unit_time_s=time)
            full_means, sparse_means = [], []
            reference = sample(fourth_order_force(full,dx)/side,meta,s,z,means=full_means)
            for actual,expected in zip(rings(phi,s,z,length,time,dx,means=sparse_means),reference,strict=True):
                np.testing.assert_allclose(actual,expected,rtol=0,atol=2.e-12)
            np.testing.assert_allclose(full_means[0],sparse_means[0],atol=2e-12,rtol=0)
            with self.assertRaises(ValueError):
                rings(phi,s,[1.1],length,time,dx)

    def test_independent_extremes(self):
        data = {}
        for i,key in enumerate(GRIDS):
            # Residual constant at 1, but independent extremes permit 0.
            mid = np.array([2.+i,2.,2.])
            vertical = mid/[2.,3.,4.]+[1.,3.,-2.]
            data[key] = dict(spherical_radii_kpc=[2.,3.,4.],even_radial_excess_m_s2=[mid],heights_kpc=[1.],
                             midplane_excess_m_s2=mid,vertical_excess_m_s2=[vertical],
                             vertical_residual_m_s2=[vertical-mid/[2.,3.,4.]])
        out = sensitivity(data)
        np.testing.assert_allclose(out['spherical_pair_error_floor_m_s2'],[[0.,2.25,1.6]])
        data.pop(GRIDS[-1])
        with self.assertRaises(ValueError):
            sensitivity(data)

    def test_both_potentials_sampled_before_release(self):
        from ngc2403_fr02_periodic_boxes import solve_disc
        length = 64*KPC_CM
        time = 1.e16
        contract = dict(unit_length_cm=length,unit_density_g_cm3=1.e-24,
                        stellar_mass_to_light=.5,gas_taper_start_code=.3,gas_taper_end_code=.4,
                        star_exp_scaleheight_code=.02,gas_exp_scaleheight_code=.01)
        profile = np.array([[0.,1.],[.2,.1],[.3,0.]])
        s = np.array([4.,7.,12.])
        fields = []
        def capture(phi,speed):
            acc = rings(phi,s,[.5,1.],length,time,1/64)
            np.testing.assert_allclose(np.sqrt(acc[0]*s*KPC_CM/100)/1000,speed,rtol=1.e-12)
            fields.append(acc)
        solve_disc(profile,profile,contract,.5,32,s,time,1,dx=1/64,sample_field=capture)
        self.assertEqual(len(fields),2)
        self.assertTrue(np.all(fields[1][2]>fields[0][2]))

    def test_compiled_reference(self):
        from copy import deepcopy
        from ngc2403_vertical_grids import RUNS, compare, crosscheck
        length,time = 64*KPC_CM,1.e16
        s = np.array([1.06,1.16,2.37])
        b = (s*1.e-11,np.ones((2,3))*2.e-11,np.ones((2,3))*3.e-11)
        q = tuple(2*v for v in b)
        row = dict(box_kpc=64,cell_kpc=.125,**compare(s,[.5,1.],b,q))
        archive = deepcopy(row)
        archive['inputs'] = [dict(snapshot_sha256=d,nmesh=512,boxlen_code=1,dx_kpc=.125,
                                  unit_length_cm=length,unit_time_s=time) for d in RUNS['05'][1:]]
        def check(ref):
            return crosscheck(row,ref,'05',length,time)
        self.assertEqual(list(check(archive).values()),[0.]*6)
        for key in check(archive):
            bad = deepcopy(archive)
            bad[key] = -np.asarray(bad[key])
            with self.assertRaises(AssertionError):
                check(bad)
        bad = deepcopy(archive)
        for model in ('newtonian','qumond'):
            bad[model+'_radial_m_s2'][0][0] += 1.e-16
        with self.assertRaises(AssertionError):
            check(bad)
        with self.assertRaises(ValueError):
            crosscheck(row,archive,'07',length,time)
        archive['inputs'][0]['unit_time_s'] *= 10
        with self.assertRaises(AssertionError):
            check(archive)

    def test_nesting_on_matched_spheres(self):
        from ngc2403_vertical import compare
        s = np.sqrt([2.,4.0625])
        z = np.array([.25,1.])[:,None]
        r = np.sqrt(s**2-z**2)
        zero = (s*0,r*0,r*0)
        def result(radial,vertical):
            return compare(s,z[:,0].tolist(),zero,(s,radial,vertical))
        kuzmin = result(r,z+1+0*r)
        data = dict.fromkeys(GRIDS,kuzmin)
        out = sensitivity(data)['spheroid_nesting']
        self.assertGreater(out['extra_error_floor_m_s2'],0.)
        self.assertEqual(out,kuzmin['spheroid_nesting'])
        inner,outer = out['crossing_pair']
        self.assertAlmostEqual(inner['radius_kpc'],1.)
        self.assertAlmostEqual(outer['radius_kpc'],2.)
        sphere = result(r,z+0*r)
        data[GRIDS[-1]] = sphere
        out = sensitivity(data)['spheroid_nesting']
        self.assertEqual(out['extra_error_floor_m_s2'],0.)
        self.assertIsNone(out['crossing_pair'])

    def test_frozen_bends(self):
        from ngc2403_frozen_bends import evaluate
        r = np.r_[np.linspace(1.06,1.47,5),np.linspace(1.47,1.87,5)[1:],
                  np.linspace(1.97,2.37,5),np.linspace(2.37,2.78,5)[1:]]
        b = np.full((5,len(r)),1.e-10)
        dark = np.full((9,len(r)),1.e-11)
        q = 1.e-10*10**(.3*np.log10(r)**2)
        q = np.tile(q,(5,1))
        out = evaluate(r,b,q,dark)
        np.testing.assert_allclose(out['qumond_dex'],0.,atol=1.e-14)
        self.assertEqual(out['gap']['signed_margin_dex'],0.)
        b[-1,13] *= .905
        q[:,13] *= 10**.05
        out = evaluate(r,b,q,dark)
        self.assertEqual(out['passes_all'],{'0.03':False,'0.05':True})
        self.assertGreater(out['gap']['signed_margin_dex'],0.)
        b[-1,13] *= .9
        self.assertFalse(evaluate(r,b,q,dark)['passes_all']['0.05'])
        r[17] += .01
        with self.assertRaises(AssertionError):
            evaluate(r,b,q,dark)

    def test_mesh_box_interaction(self):
        from ngc2403_frozen_bends import mesh_response
        rows = [dict(box_kpc=x,cell_kpc=y) for x,y in GRIDS]
        w = np.array([.5,-1,.5,0,-.5,1,-.5])
        q = np.ones((5,7))
        b = q.copy()
        dark = np.arange(1,10)[:,None]*np.ones((9,7))
        q[:,5] = 10.**np.array([0.,.1,.3,.2,.3])
        b[4,1] = 2.
        out = mesh_response(rows,b,q,dark,w)
        np.testing.assert_allclose(out["interaction"]["qumond_dex"],0.,atol=1e-14)
        expected = np.log10((dark[:,1]+2)/(dark[:,1]+1))
        np.testing.assert_allclose(out["interaction"]["gap_dex"],expected)
        for hi,lo in (("mesh_128","mesh_64"),("box_fine","box_coarse")):
            np.testing.assert_allclose(np.subtract(out[hi]["gap_dex"],out[lo]["gap_dex"]),expected)
        terms = np.array(out["interaction"]["gap_ring_terms_dex"])
        np.testing.assert_allclose(terms[:,1],expected)
        self.assertEqual(terms.shape,(9,6))
        reversed_out = mesh_response(rows[::-1],b[::-1],q[::-1],dark,w)
        np.testing.assert_allclose(reversed_out["interaction"]["gap_dex"],expected)
        with self.assertRaises(ValueError):
            mesh_response(rows[:-1]+rows[:1],b,q,dark,w)

    def test_annular_gauss_law(self):
        from ngc2403_vertical_grids import flux_inventory,excess_flux,cylinder_flux
        n = 32
        length = KPC_CM*8
        time = np.sqrt(length/100)
        dx = 1/64
        x,y,z = (np.indices((n,n,n))+.5)*dx
        # Anisotropic quadratic has exact linear forces even between nodes.
        def run(a,b,c):
            return flux_inventory(.5*(a*x*x+b*y*y+c*z*z),length,time,dx)
        baseline = run(1,2,3)
        for coeff in [(2,5,4),(3,2,1),(0,0,0)]:
            result = excess_flux(baseline,run(*coeff))
            scaled = np.array(result["four_pi_G_delta_rho_s2"])*time**2
            np.testing.assert_allclose(scaled,sum(coeff)-6,atol=2e-12)
            terms = np.asarray(result["flux_over_2pi_kpc2_m_s2"])
            np.testing.assert_allclose(terms[:,:,0,3],-terms[:,:,1,2],atol=1.e-14)
        with self.assertRaises(ValueError):
            cylinder_flux(x,length,time,dx,(1,2),(.5,.5),8)

    def test_annular_ranges(self):
        from ngc2403_vertical_grids import excess_flux,flux_ranges
        grids = {}
        for k in GRIDS:
            row = excess_flux(np.ones((2,2,2,4)),np.zeros((2,2,2,4)))
            grids[k] = dict(annular_flux=row)
        grids[GRIDS[-1]]["annular_flux"]["four_pi_G_delta_rho_s2"][0][0][1] = 1.e-18
        floor = np.array(flux_ranges(grids)["minimum_four_pi_G_background_s2"])
        self.assertEqual(floor[0,1],0)
        self.assertGreater(floor[1,1],0)
        grids[GRIDS[-1]]["annular_flux"]["height_edges_kpc"][0][1] = .45
        with self.assertRaises(AssertionError):
            flux_ranges(grids)

    def test_density_order(self):
        from ngc2403_vertical_grids import density_order
        r,z = [[1.,2.],[3.,4.]],[[0.,1.],[1.,2.]]
        def test(x):
            return density_order(np.array(x)/(KPC_CM/100),r,z)
        self.assertEqual(test([[4.,2.],[3.,1.]])["joint_floor_m_s2"],0.)
        # Unit slab width and height give a surface gain of 4 per slab.
        # The two violated edges link extrema two units apart.
        rising = test([[0.,1.],[1.,2.]])
        np.testing.assert_allclose(rising["single_floor_m_s2"],.125)
        self.assertAlmostEqual(rising["joint_floor_m_s2"],.25)
        for offset in (-50.,5.):
            shifted = test(np.array([[0.,1.],[1.,2.]])+offset)
            self.assertAlmostEqual(shifted["joint_floor_m_s2"],.25)
        # Raising both inner layers consumes the shared cap with opposite
        # signs. Each annulus can gain only 3 per slab on average.
        radial = test([[0.,0.],[1.,1.]])
        self.assertAlmostEqual(radial["joint_floor_m_s2"],1/6)
        self.assertAlmostEqual(test([[1.e12,0.],[0.,1.]])["joint_floor_m_s2"],.125)
        with self.assertRaises(ValueError):
            density_order(np.ones((2,2)),r,[[0.,1.],[1.5,2.]])

    def test_common_contrast(self):
        from ngc2403_vertical_grids import density_order
        r,z = [[1.,2.],[3.,4.]],[[0.,1.],[1.,2.]]
        def mix(samples):
            return density_order(np.array(samples)/(KPC_CM/100),r,z,mixture=True)
        a = np.array([[0.,0.],[1.,1.]])
        b = np.array([[0.,1.],[0.,1.]])
        result = mix([a,2*a+9])
        self.assertAlmostEqual(result["common_floor_m_s2"],1/6)
        np.testing.assert_allclose(result["contrast_m_s2"],[1/6,1/3])
        np.testing.assert_allclose(result["mixture_weights"],[1.,0.],atol=1.e-10)
        # Each sample violates a different condition. No shared violation.
        for x in (a-b,b-a):
            self.assertGreater(mix([x])["common_floor_m_s2"],0.)
        cancelled = mix([a-b,b-a])
        self.assertAlmostEqual(cancelled["common_floor_m_s2"],0.)
        np.testing.assert_allclose(cancelled["mixture_weights"],[.5,.5])
        self.assertEqual(mix([a*0])["common_floor_m_s2"],0.)
        self.assertAlmostEqual(mix([a*1.e-12])["common_floor_m_s2"]*1.e12,1/6)

    def test_archived_face_means(self):
        from ngc2403_vertical import compiled_flux
        from ngc2403_vertical_grids import check_surfaces, flux_inventory
        n = 16
        dx = 1/(2*n)
        length,time = 8*KPC_CM,1.e16
        meta = dict(unit_length_cm=length,unit_time_s=time)
        r = np.r_[np.linspace(1.06,1.47,5),np.linspace(1.47,1.87,5)[1:],
                  np.linspace(1.97,2.37,5),np.linspace(2.37,2.78,5)[1:]]
        data = {}
        archive = dict(spherical_radii_kpc=r.tolist(),surface_flux_over_2pi_kpc2_m_s2=data)
        reflected = []
        rng = np.random.default_rng(42)
        for name in ("newtonian","qumond"):
            phi = rng.normal(size=(n,n,n))
            full = phi
            for axis in range(3):
                full = np.concatenate((np.flip(full,axis),full),axis=axis)
            data[name] = compiled_flux(fourth_order_force(full,dx),meta,r).tolist()
            reflected.append(flux_inventory(phi,length,time,dx))
        errors = check_surfaces(reflected,archive)
        self.assertLess(np.max(list(errors.values())),1.e-21)
        # Both the model difference and each net flux hide this error.
        for values in data.values():
            values[1][0][1][0] += 1.e-16
            values[1][0][1][1] -= 1.e-16
        with self.assertRaises(AssertionError):
            check_surfaces(reflected,archive)


class FreeStellarTest(unittest.TestCase):
    def test_one_common_ml_and_spherical_mass(self):
        from ngc2403_vertical_grids import free_stellar_fit
        s = np.array([2.,3.,5.,7.])
        h = np.array([.5,1.])
        b = np.ones((3,4))*1e-11
        high = b.copy()
        high[1:] *= 2
        halo = np.vstack([np.ones(4),h[:,None]/s])*1e-10/s**2
        target = b+.6*(high-b)+halo
        result = free_stellar_fit(s,h,target,b,high)
        self.assertAlmostEqual(result["stellar_ml"],.62)
        np.testing.assert_allclose(result["halo_midplane_m_s2"],halo[0],rtol=1e-8)
        self.assertLess(result["max_error_m_s2"],1e-19)
        target[1,0] += 2e-11
        self.assertGreater(free_stellar_fit(s,h,target,b,high)["max_error_m_s2"],0.)

    def test_no_stellar_leverage(self):
        from ngc2403_vertical_grids import free_stellar_fit
        b = np.zeros((2,1))
        # min max(|a-2|, |a/2-4|) at a=4.
        result = free_stellar_fit([2.],[1.],np.array([[2.],[4.]])*1e-11,b,b)
        self.assertAlmostEqual(result["max_error_m_s2"]/1e-11,2.)
