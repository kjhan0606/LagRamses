import unittest
import numpy as np

from analyze_qumond_spherical_reference import fourth_order_force, periodic_poisson, central_divergence, FOURPI
from ddo52_projection import sphere_density, sphere_rows, project, split, discrete_reference, A0_CGS, UNITS_TIME_S
from ddo154_fixed_field import KPC_CM
from rar_zoom_field_split import project_in_place


class Projection(unittest.TestCase):
    def test_compensated_sphere(self):
        # Along every radius the enclosed source is proportional to u^3(1-u^2)^6.
        n = 32
        rho = sphere_density(n,.25,1.)
        self.assertTrue(rho.min()<0<rho.max())
        self.assertLess(abs(rho.sum())/abs(rho).sum(),1.e-4)
        self.assertTrue(np.all(rho[:8]==0.))
        with self.assertRaises(ValueError):
            sphere_density(n,.5,1.)
        with self.assertRaises(ValueError):
            list(sphere_rows(n,32.,np.array([2.,4.,8.]),12.))

    def test_spherical_refinement(self):
        radii = np.array([2.,4.,6.])
        coarse,fine = [list(sphere_rows(n,32.,radii,12.)) for n in (32,64)]
        self.assertEqual(len(fine),3)
        for a,b in zip(coarse,fine,strict=True):
            self.assertEqual(a["exact_dex"],b["exact_dex"])
            for k in ("field_max_radial_relative","newton_max_radial_relative","field_max_tangent_relative",
                      "field_error_dex","projected_error_dex","centred_error_dex","gap_dex"):
                self.assertLess(abs(b[k]),abs(a[k]),k)
            self.assertLess(abs(b["field_error_dex"]),.01)
            self.assertLess(abs(b["gap_dex"]),.01)

    def test_gradient_curl_and_null(self):
        n = 16
        x,y,z = np.indices((n,)*3)
        rng = np.random.default_rng(51)
        gradient = fourth_order_force(rng.normal(size=x.shape),1.)
        a,b,_ = fourth_order_force(rng.normal(size=x.shape),1.)
        curl = np.array([b,-a,np.zeros_like(a)])
        null = np.array([(-1.)**x,(-1.)**(y+z),(-1.)**(x+y+z)])
        v,mean,parity = project(gradient+curl+null+3.)
        np.testing.assert_allclose(v,gradient,atol=1.e-13)
        np.testing.assert_allclose(mean,3.)
        np.testing.assert_allclose(parity,null[:,:2,:2,:2],atol=1.e-13)
        np.testing.assert_allclose(project(v)[0],v,atol=1.e-13)

    def test_longitudinal_axis_mismatch(self):
        n = 16
        x = np.indices((n,)*3)[0]
        excess = np.zeros((3,n,n,n))
        excess[0] = np.cos(np.pi*x/2)
        actual = fourth_order_force(periodic_poisson(-central_divergence(excess,1.)/FOURPI,1.),1.)
        np.testing.assert_allclose(project(excess)[0],excess,atol=1.e-13)
        np.testing.assert_allclose(actual,2*excess/3,atol=1.e-13)

    def test_oblique_input_and_output(self):
        n = 16
        def solve(u):
            return fourth_order_force(periodic_poisson(-central_divergence(u,1.)/FOURPI,1.),1.)
        for modes,bound in [([1,3,6],.25),([1,2,4],1/7)]:
            q = 2*np.pi*np.array(modes)/n
            s = np.sin(q)
            t = s*(4-np.cos(q))/3
            p2,p4 = (np.outer(a,a)/(a@a) for a in (s,t))
            k = np.outer(t,s)/(4*np.sum(np.sin(q/2)**2))
            self.assertTrue(0.01 < np.linalg.norm(p4-p2,ord=2) <= bound)
            wave = np.cos(np.einsum("i,ijkl->jkl",q,np.indices((n,)*3)))
            for direction in np.eye(3):
                u = direction[:,None,None,None]*wave
                centred = u.copy()
                project_in_place(centred,1.)
                actual = solve(u)
                for grid,matrix in ((centred,p2),(project(u)[0],p4),(actual,k)):
                    np.testing.assert_allclose(grid,(matrix@direction)[:,None,None,None]*wave,atol=1.e-13)
                np.testing.assert_allclose(solve(centred),actual,atol=1.e-13)
                np.testing.assert_allclose(project(actual)[0],actual,atol=1.e-13)

    def test_sector_perturbations(self):
        from ddo52_projection import sector_margins, contrast, PRIMARY
        def margins(pos,neg):
            return [dict(mesh=256,box_kpc=64,weighting="natural",selection=side+"_major_axis",gap_dex=d)
                    for side,d in (("positive",pos),("negative",neg))]
        rows = margins(-.036,.010)
        out, = sector_margins(rows[::-1])
        self.assertTrue(out["opposite_signs"])
        self.assertAlmostEqual(out["positive_minus_negative_dex"],-.046)
        def increase(e):
            return contrast(np.asarray(PRIMARY),10.**np.array([-e,e,-e]))
        self.assertAlmostEqual(.010-increase(out["sign_radius_dex"]),0.)
        self.assertAlmostEqual(.046-2*increase(out["order_radius_dex"]),0.)
        self.assertAlmostEqual(contrast(np.asarray(PRIMARY),np.full(3,1.23)),0.)
        tie, = sector_margins(margins(.016,.016))
        self.assertFalse(tie["opposite_signs"])
        self.assertEqual(tie["order_radius_dex"],0.)
        zero, = sector_margins(margins(0.,-.01))
        self.assertFalse(zero["opposite_signs"])
        self.assertEqual(zero["sign_radius_dex"],0.)
        for bad in (rows[:1],rows+rows[:1],margins(.01,np.nan)):
            with self.assertRaises(ValueError):
                list(sector_margins(bad))

    def test_ring_split(self):
        n = 32
        xyz = (np.indices((n,)*3)+.5-n/2)
        rho = np.exp(-np.sum(xyz**2,axis=0)/5.)
        geometry = dict(unit_length_cm=32*KPC_CM)
        a0 = A0_CGS*UNITS_TIME_S**2/geometry["unit_length_cm"]
        newton,qumond = discrete_reference(rho,1/n,a0)
        rows = list(split(newton,qumond,a0,geometry,np.array([2.,4.,6.])))
        # Cell-centred reflection exchanges even and odd indices. The means
        # on the eight parity sublattices need not vanish individually.
        g = np.linalg.norm(newton,axis=0)
        extra = newton*(np.sqrt(.25+a0/g)-.5)
        parity = extra.reshape(3,n//2,2,n//2,2,n//2,2).mean(axis=(1,3,5))
        parity -= extra.mean(axis=(1,2,3))[:,None,None,None]
        expected = np.linalg.norm(parity)/np.sqrt(8)*geometry["unit_length_cm"]/(100*UNITS_TIME_S**2)
        self.assertGreater(expected,0.)
        self.assertEqual(len(rows),3)
        for row in rows:
            shifts = [v for k,v in row.items() if k.endswith("_shift_dex")]
            self.assertEqual(len(shifts),5)
            self.assertAlmostEqual(sum(shifts),row["gap_dex"],places=13)
            self.assertAlmostEqual(row["projection_shift_dex"]-row["projection2_dex"],
                                   row["p4_minus_p2_dex"],places=13)
            self.assertAlmostEqual(row["operator2_dex"]-row["operator_shift_dex"],
                                   row["p4_minus_p2_dex"],places=13)
            self.assertAlmostEqual(row["mean_shift_dex"],0.,places=12)
            np.testing.assert_allclose(row["nyquist_rms_m_s2"],expected,rtol=1.e-10,atol=0.)

    def test_stability_pairs_before_extrema(self):
        from ddo52_projection import stability, METRICS, AZIMUTH_SELECTIONS, REDUCTIONS, GRIDS
        controls, rows = [], []
        for selection,scale in zip(AZIMUTH_SELECTIONS,(0.,2.,-1.),strict=True):
            for (mesh,factor),value in zip(GRIDS,(1.,3.,4.,7.),strict=True):
                base = dict(selection=selection,mesh=mesh,box_kpc=64*factor,**dict.fromkeys(METRICS,0.))
                controls.append(dict(base,gap_dex=value,operator_shift_dex=value,operator2_dex=value))
                for m in REDUCTIONS:
                    term = scale*value
                    if m=="robust" and factor==2:
                        term = -term
                    rows.append(dict(base,weighting=m,gap_dex=term,projection_shift_dex=term,
                                     p4_minus_p2_dex=term,operator2_dex=term))
        result = list(stability(rows[::-1],controls))
        self.assertEqual(len(result),72)
        by = {(r["weighting"],r["selection"],r["metric"]):r for r in result}
        pair = by["natural","positive_minus_negative","gap_dex"]
        self.assertEqual(pair["base_to_wide_dex"],12.)
        self.assertEqual(by["natural","positive_minus_negative","p4_minus_p2_dex"]["base_to_wide_dex"],12.)
        self.assertEqual(pair["base_to_fine_dex"],3.)
        self.assertTrue(pair["smaller_fine_step"])
        self.assertTrue(pair["same_sign"])
        self.assertFalse(pair["same_sign_both_maps"])
        self.assertEqual(pair["sphere_fine_dex"],0.)
        self.assertFalse(by["natural","full_ring","gap_dex"]["same_sign"])
        for bad in (rows[:-1],rows+rows[:1],[dict(rows[0],gap_dex=np.nan)]+rows[1:]):
            with self.assertRaises(ValueError):
                list(stability(bad,controls))
        with self.assertRaises(AssertionError):
            list(stability(rows,[dict(controls[0],gap_dex=99.)]+controls[1:]))
        with self.assertRaises(AssertionError):
            list(stability([dict(rows[0],projection2_dex=1.)]+rows[1:],controls))
