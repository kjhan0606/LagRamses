import unittest
from unittest.mock import patch
import numpy as np

from ddo154_column import distances, halo_v2, radial_v2, speeds
from ddo154_vertical import quadrature
from ngc2403_fr02_periodic_boxes import KPC_CM, ring_speeds


class RadialTest(unittest.TestCase):
    def test_vertical_variation(self):
        cell = .1
        x = (np.arange(48)+.5)*cell
        r = np.array([.7,1.1,2.2])
        z,w = quadrature(.2,cell)
        phi = .5*(x[:,None,None]**2+x[None,:,None]**2)*(1+x**2)
        fields = radial_v2(phi,r,z,cell,2.)
        expected = 4*r[:,None]**2*np.interp(z,x,1+x*x)
        np.testing.assert_allclose(fields[2],expected,rtol=1.e-12)
        v = speeds(fields,z,w,.2)
        np.testing.assert_allclose(v["midplane_mean"],2*r*np.sqrt(1+x[0]**2))
        np.testing.assert_allclose(v["column_16h"],2*r*np.sqrt(1+2*.2**2),rtol=.002)
        self.assertTrue(np.all(v["column_16h"]>v["column_12h"]))

    def test_same_as_full_mirrored_plane(self):
        x = np.arange(36)+.5
        phi = (x[:,None,None]**4+1.8*x[None,:,None]**2+x**2)
        r = np.array([.75,4.,7.3,8.2])
        median,mean,_ = radial_v2(phi,r,np.array([0.,.4]),1.,1.)
        speed = ring_speeds(phi,r,KPC_CM,KPC_CM/1.e5,dx=1.)
        np.testing.assert_allclose(median,speed**2,rtol=1.e-12)
        self.assertGreater(np.max(abs(median-mean)),1.)

    def test_projection(self):
        with patch("ddo154_column.dm_v2",return_value=25.):
            halo = dict(dmo_m200c_msun=1.,r200c_kpc=2.,c200c=4.)
            np.testing.assert_allclose(halo_v2(np.array([3.]),np.array([0.,4.]),halo),[[25.,9.]])

    def test_free_speed_scale(self):
        v = np.array([20.,30.,40.])
        cov = np.eye(3)+.2
        obs = dict(speed_kms=2*v,cov_dex2={"test":cov})
        self.assertAlmostEqual(distances(v,obs)["test"],0.)
        obs["speed_kms"][1] *= 10.
        self.assertAlmostEqual(distances(v,obs)["test"],np.sqrt(8/3))

    def test_invalid(self):
        with self.assertRaises(ValueError):
            radial_v2(np.zeros((8,8,8)),np.array([1.]),np.array([6.]),1.,1.)


class PressureTest(unittest.TestCase):
    def test_known_squared_speed_crossing(self):
        from ddo154_column import pressure_path
        n = np.ones(3)
        q = np.array([2.,1.,1.])
        for first,last,expected in ((n,q,1/3),(q,n,2/3)):
            row = pressure_path(q,n,first,last,np.eye(3))
            self.assertEqual(row["status"],"unique_crossing")
            self.assertAlmostEqual(row["pressure_fraction"],expected)
            self.assertAlmostEqual(sum(row["centered_ring_terms"]),row["circular_gap2"]-row["rotation_gap2"])
        self.assertEqual(pressure_path(q,n,n,[1.1,1.,1.],np.eye(3))["status"],"no_crossing")
        self.assertEqual(pressure_path(q,n,n,np.sqrt(q),np.eye(3))["status"],"endpoint_near_tie")

    def test_rescaling_and_degenerate_models(self):
        from ddo154_column import pressure_path
        x = np.arange(1.,5.)
        cov = np.eye(4)+.1
        row = pressure_path(x,x[::-1],x,2*x,cov)
        self.assertAlmostEqual(row["rotation_gap2"],row["circular_gap2"])
        np.testing.assert_allclose(row["centered_ring_terms"],0.,atol=1.e-12)
        self.assertIsNone(row["pressure_fraction"])
        self.assertEqual(pressure_path(x,2*x,x,x[::-1],cov)["status"],"endpoint_near_tie")
        with self.assertRaises(ValueError):
            pressure_path(x,x,x,x,np.triu(cov))

    def test_marginal_scores(self):
        import json
        from ddo154_column import influence
        r = np.arange(1.,8.)
        cov = np.exp(-abs(r[:,None]-r[None,:]))*np.outer(r,r)*.001
        vr = 10+r**.5
        vc = vr+.02*r**2
        obs = {key:dict(speed_kms=v.tolist(),cov_dex2={"exp":cov.tolist()})
               for key,v in (("rotation_fixed_cov",vr),("circular",vc))}
        q,n = vc*1.2,vr*.8
        models = {key:{"plane":dict(speed_kms=v.tolist(),shape_distance={
            k:distances(v,o) for k,o in obs.items()})} for key,v in (("qumond",q),("halo",n))}
        row, = influence(r,models,obs)
        json.dumps(row,allow_nan=False)
        self.assertEqual(len(row["leave_one_out"]),7)
        for i,sub in enumerate(row["leave_one_out"]):
            keep = np.arange(7)!=i
            self.assertEqual(sub["omitted_kpc"],r[i])
            for v,key in ((vr,"rotation_gap2"),(vc,"circular_gap2")):
                case = dict(speed_kms=v[keep],cov_dex2={"exp":cov[np.ix_(keep,keep)]})
                dn,dq = [distances(model[keep],case)["exp"] for model in (n,q)]
                self.assertAlmostEqual(sub[key],dn**2-dq**2)
        obs["circular"]["cov_dex2"]["exp"][0][0] *= 2
        with self.assertRaises(ValueError):
            influence(r,models,obs)


class SphericalColumn(unittest.TestCase):
    def test_extremal_profiles(self):
        from ddo154_column import spherical_column
        r = np.array([1.,2.,4.])
        z,w = quadrature(.65,.125)
        s = np.hypot(r[:,None],z)
        for slope in (0,1,2,3):
            f = 60*s**(-slope)
            out = spherical_column(r,z,w,r[:,None]**2*f,z*f)
            np.testing.assert_allclose(out["minimum_common_error_v2"],0,atol=1.e-12)
            ratio = np.array(out["vertical_excess_v2"])/out["radial_excess_v2"]
            if slope in (0,3):
                np.testing.assert_allclose(ratio,out["ratio_upper" if slope==0 else "ratio_lower"],rtol=1.e-12)
            else:
                self.assertTrue(np.all((ratio>out["ratio_lower"]) & (ratio<out["ratio_upper"])))

    def test_projection_for_signed_excess(self):
        from ddo154_column import spherical_column
        from scipy.optimize import linprog
        r = np.arange(1.,7.)
        z,w = quadrature(.2,.25)
        fr = np.broadcast_to(np.array([1,10,1,-1,-1,-10])[:,None],(len(r),len(z)))
        fz = np.array([1,0,-3,2,-3,-1])[:,None]*z
        row = spherical_column(r,z,w,fr,fz)
        for g,d,lo,hi,error in zip(*(row[k] for k in ("radial_excess_v2","vertical_excess_v2",
                "ratio_lower","ratio_upper","minimum_common_error_v2")),strict=True):
            fit = linprog([0,0,1],A_ub=[[1,0,-1],[-1,0,-1],[0,1,-1],[0,-1,-1],[lo,-1,0],[-hi,1,0]],
                          b_ub=[g,-g,d,-d,0,0])
            self.assertTrue(fit.success)
            self.assertAlmostEqual(fit.fun,error)
        with self.assertRaises(ValueError):
            spherical_column(r,z,-w,fr,fz)

    def test_radial_match_dispersion(self):
        from ddo154_column import dispersion_range
        row = dict(radial_excess_v2=[4,4,4,-1],vertical_excess_v2=[5,2,0,1],
                   ratio_lower=[.25]*4,ratio_upper=[.5]*4)
        above,inside,below,missing = dispersion_range(row,[4]*4)
        self.assertAlmostEqual(above["signed_distance_kms"],3-np.sqrt(6))
        self.assertEqual(inside["signed_distance_kms"],0)
        self.assertAlmostEqual(below["signed_distance_kms"],2-np.sqrt(5))
        self.assertIsNone(missing)


class JointSphere(unittest.TestCase):
    def test_basis_and_shared_halo(self):
        from ddo154_column import sphere_basis, spherical_column, joint_sphere
        r = np.linspace(2.,6.,7)
        z,w = quadrature(.65,.125)
        edges,a = sphere_basis(r,z,w)
        s = np.hypot(r[:,None],z)
        f = np.zeros_like(s)
        for j in [0,len(edges)//3,-1]:
            u = np.minimum(1.,(edges[j]/s)**3)
            direct = np.r_[r**2*np.average(u,axis=1,weights=w/z),(z*u)@w]
            np.testing.assert_allclose(a[:,j],direct,rtol=1.e-12)
            f += 50*u
        column = spherical_column(r,z,w,f*r[:,None]**2,f*z)
        result = joint_sphere(r,z,w,column)
        self.assertLess(result["joint"]["upper_v2"],1.e-5)
        self.assertLess(result["radial_only"]["upper_v2"],1.e-5)
        self.assertTrue(np.all(np.array(result["joint"]["ball_force_per_radius_v2_kpc2"])>=0))

    def test_incompatible_local_cores(self):
        from ddo154_column import sphere_basis, spherical_column, joint_sphere
        r = np.array([1.,2.])
        z,w = quadrature(.65,.25)
        # A compact ball fixes both radial targets. Local uniform cores
        # at different densities give the same radial targets but larger D.
        s = np.hypot(r[:,None],z)
        f = np.average(100/s**3,axis=1,weights=w/z)[:,None]+np.zeros_like(s)
        column = spherical_column(r,z,w,f*r[:,None]**2,f*z)
        self.assertLess(max(column["minimum_common_error_v2"]),1.e-10)
        result = joint_sphere(r,z,w,column)
        self.assertLess(result["radial_only"]["upper_v2"],1.e-7)
        self.assertGreater(result["additional_error_lower_v2"],1.)
        edges,a = sphere_basis(r,z,w)
        joint = result["joint"]
        p = np.array(joint["dual_weights"])
        self.assertLessEqual(abs(p).sum(),1.+1.e-12)
        self.assertLessEqual(max(p@a),1.e-12)
        self.assertAlmostEqual(joint["lower_v2"],joint["upper_v2"],places=6)
        np.testing.assert_allclose(a[:,np.searchsorted(edges,joint["ball_radii_kpc"])]@
                                   joint["ball_force_per_radius_v2_kpc2"],joint["predicted_v2"])

    def test_single_ring_agrees_with_analytic_limits(self):
        from ddo154_column import spherical_column, joint_sphere
        r = np.array([2.5])
        z,w = quadrature(.2,.0625)
        for g,d in ((1000.,100.),(1000.,0.),(-10.,4.),(0.,0.)):
            col = spherical_column(r,z,w,np.full((1,len(z)),g),np.full((1,len(z)),d/w.sum()))
            expected = col["minimum_common_error_v2"][0]
            fit = joint_sphere(r,z,w,col)["joint"]
            for key in ("lower_v2","upper_v2"):
                self.assertAlmostEqual(fit[key],expected,places=6)


class GridSphere(unittest.TestCase):
    def test_one_ring_interval(self):
        from ddo154_column import grid_sphere
        r = np.array([2.])
        z,w = quadrature(.2,.125)
        def row(g,d):
            return dict(radial_excess_v2=[g],vertical_excess_v2=[d])
        f = grid_sphere(r,z,w,[row(10,3),row(20,4)])
        slope = (w@z)/4
        expected = (3-slope*20)/(1+slope)
        for side in ("lower","upper"):
            self.assertAlmostEqual(f["minimum_additional_error_"+side+"_v2"],expected)
        self.assertEqual(f["radial_vertex_count"],2)
        # Neither supplied point is feasible but a mixed target is.
        mixed = grid_sphere(r,z,w,[row(10,slope*20),row(20,4)])
        self.assertLess(mixed["minimum_additional_error_upper_v2"],1.e-9)
        np.testing.assert_allclose(mixed["joint_box"]["nearest_target_v2"],[20,slope*20],rtol=1.e-13)

    def test_radial_mismatch_and_shared_targets(self):
        from ddo154_column import grid_sphere, sphere_distance, sphere_basis
        r = np.array([1.,2.])
        z,w = quadrature(.65,.25)
        edges,a = sphere_basis(r,z,w)
        columns = [dict(radial_excess_v2=[2.,14.],vertical_excess_v2=[12.,10.]),
                   dict(radial_excess_v2=[3.,16.],vertical_excess_v2=[13.,11.])]
        out = grid_sphere(r,z,w,columns)
        self.assertEqual(out["radial_vertex_count"],4)
        self.assertGreater(out["minimum_additional_error_lower_v2"],0)
        for t in (0.,.25,.5,1.):
            y = np.array([2+t,16-2*t,12+t,11-t])
            joint = sphere_distance(edges,a,y)
            radial = sphere_distance(edges,a[:2],y[:2])
            self.assertLessEqual(out["minimum_additional_error_lower_v2"],
                                 joint["upper_v2"]-radial["lower_v2"]+1.e-9)
        same = grid_sphere(r,z,w,columns[:1])
        self.assertAlmostEqual(same["minimum_additional_error_lower_v2"],
                               same["minimum_additional_error_upper_v2"],places=6)

    def test_seven_rings(self):
        from ddo154_column import grid_sphere
        r = np.linspace(2.,6.,7)
        z,w = quadrature(.2,.25)
        rows = [dict(radial_excess_v2=100*r+i,vertical_excess_v2=20+r-i) for i in range(4)]
        out = grid_sphere(r,z,w,rows)
        self.assertEqual(out["radial_vertex_count"],128)
        self.assertGreater(out["minimum_additional_error_lower_v2"],0.)
        self.assertLessEqual(out["minimum_additional_error_lower_v2"],out["minimum_additional_error_upper_v2"])


def synthetic_weights(r):
    return np.linalg.qr(np.vander(np.log10(r),3),mode="complete")[0][:,3:5].T


class CommonDriftTest(unittest.TestCase):
    def test_incompatible_individual_choices(self):
        from ddo154_column import common_drift
        # Each constraint separately permits a positive gap, at opposite ends.
        for cut,status in ((.6,"excluded"),(.5,"unresolved"),(.4,"attainable")):
            row = common_drift([-cut,1-cut],[[1],[-1]])
            self.assertEqual(row["status"],status)
            self.assertAlmostEqual(row["minimum_gap"],.5-cut)
            self.assertAlmostEqual(row["upper_bound"],.5-cut)
            np.testing.assert_allclose(row["dual_weights"],[.5,.5])

    def test_common_log_interval(self):
        from ddo154_column import shared_log_interval
        # Neither endpoint is unanimous, but the interior can be.
        region = shared_log_interval([-1,3,1],[3,-1,1],.2)
        np.testing.assert_allclose(region["bounds"],[.3,.7])
        self.assertEqual(region["limiting_rows"],[0,1])
        self.assertEqual(region["included"],[False,False])
        self.assertIsNone(shared_log_interval([-1,1],[1,-1],0))
        self.assertIsNone(shared_log_interval([1,0],[1,0],0))
        self.assertEqual(shared_log_interval([0],[1],0)["included"],[False,True])
        self.assertEqual(shared_log_interval([1],[1],0)["included"],[True,True])
        with self.assertRaises(ValueError):
            shared_log_interval([np.nan],[1],0)

    def test_single_ring_reversal_and_mixed_baseline(self):
        from ddo154_column import pressure_windows, shape_slope
        r = np.arange(1.,8.)
        vr = np.full(7,30.)
        vc = vr.copy()
        vc[3] = 35.
        c = np.eye(7)*.01
        m = shape_slope(vc,vr,c)*2*np.log10(vc/vr)
        for sign in (1,-1):
            q,n = (vc,vr) if sign==1 else (vr,vc)
            terms = np.array([m,sign*m])
            result = pressure_windows(r,-terms.sum(axis=1)/2,terms,vr,vc,
                                      [vc,q],[vr,n],["a","a"],{"a":c})
            singles = result["windows"][:7]
            if sign==1:
                self.assertEqual(result["minimum_reversal_count"],1)
                region = singles[3]["log_restoration"]["nfw"]
                self.assertAlmostEqual(region["bounds"][0],.5)
                self.assertEqual(region["included"],[False,True])
                changes = region["peak_speed_change_at_bounds_kms"]
                np.testing.assert_allclose(changes,[35-np.sqrt(35*30),5])
                self.assertIsNone(singles[0]["log_restoration"]["nfw"])
                self.assertEqual([w["first_kpc"] for w in singles if w["ordering"]=="nfw"],[4.])
            else:
                self.assertEqual(result["corrected_ordering"],"mixed_or_tied")
                self.assertIsNone(result["minimum_reversal_count"])

    def test_common_profile(self):
        import json
        from ddo154_column import influence,joint_pressure
        r = np.arange(1.,8.)
        vr = 30+r
        vc = vr+0.2*r**2
        c = np.eye(7)*.01
        cov = {"independent":c.tolist(),"correlated":(c+.001).tolist()}
        obs = {k:dict(speed_kms=v.tolist(),cov_dex2=cov)
               for k,v in (("rotation_fixed_cov",vr),("circular",vc))}
        def model(v):
            return dict(column_16h=dict(speed_kms=v.tolist(),
                        shape_distance={k:distances(v,o) for k,o in obs.items()}))
        group = []
        for i in range(4):
            models = dict(qumond=model(vc*(1+.03*i)),halo=model(vr))
            group.append(dict(radial=models,box_kpc=64,mesh=128*2**i,height_kpc=.2,
                              pressure_paths=influence(r,models,obs)))
        result, = joint_pressure(group,obs,r,synthetic_weights(r))
        json.dumps(result,allow_nan=False)
        mix = result["covariance_mixture"]
        self.assertEqual(mix["covariance_endpoints"],["independent","correlated"])
        for name,degree in (("bends",1),("shape",5),("other_shape",7)):
            self.assertEqual(mix[name]["degree"],degree)
            for bound in ("necessary","sufficient"):
                np.testing.assert_allclose(mix[name]["qumond"][bound]["bounds"],[.5,1.],atol=1.e-6)
                np.testing.assert_allclose(mix[name]["nfw"][bound]["bounds"],[0.,.5],atol=1.e-6)
        self.assertEqual(mix["bends"]["qumond"]["sufficient"],mix["bends"]["qumond"]["necessary"])
        np.testing.assert_allclose(mix["bends"]["endpoint_crossings"],.5,atol=1.e-9)
        scan = result["restore_rotation"]
        self.assertEqual(scan["corrected_ordering"],"qumond")
        windows = scan["windows"]
        self.assertEqual(len(windows),28)
        self.assertEqual(windows[-1]["ordering"],"nfw")
        np.testing.assert_allclose(windows[-1]["gap2"],result["rotation_gap2"])
        self.assertEqual(scan["minimum_reversal_count"],
                         min(w["count"] for w in windows if w["ordering"]=="nfw"))
        self.assertEqual([w["first_kpc"] for w in windows[:7]],r.tolist())
        for key in ("qumond","nfw"):
            self.assertEqual(result[key]["status"],"attainable")
            self.assertEqual(len(result[key]["signed_gaps"]),8)
            self.assertTrue(np.all(np.array(result[key]["signed_gaps"])>0))
        with self.assertRaisesRegex(ValueError,"duplicate"):
            joint_pressure([group[0]]*4,obs,r,synthetic_weights(r))

    def test_archive_replay(self):
        from ddo154_column import archived_pressure
        r = np.arange(1.,8.)
        b = 20+r
        n = np.sqrt(b*b+100.)
        q = 25+r**2/4
        cov = {"a":np.eye(7).tolist(),"b":(np.eye(7)+.1).tolist()}
        obs = {k:dict(speed_kms=v.tolist(),cov_dex2=cov)
               for k,v in (("rotation_fixed_cov",n),("circular",q))}
        def bend(v,o,label):
            w = synthetic_weights(r)
            y = w @ (2*np.log10(np.asarray(o["speed_kms"])/v))
            return np.linalg.norm(np.linalg.solve(np.linalg.cholesky(w@cov[label]@w.T),y))
        scores = {k:{"halo":{label:dict(free_scale=dict(qumond=distances(q,o)[label],
                     nominal_nfw=distances(n,o)[label]),bends=dict(qumond=bend(q,o,label),
                     nominal_nfw=bend(n,o,label))) for label in cov}} for k,o in obs.items()}
        grids = [(64,256),(64,512),(64,1024),(128,1024)]
        profile = dict(weights=synthetic_weights(r),observations=obs,scored_indices=list(range(7)),settings=[
            dict(height_kpc=h,box_kpc=box,mesh=mesh,baryon_kms=b,qumond_kms=q,scores=scores)
            for h in (.2,.65) for box,mesh in grids])
        anchors = dict(halo=[dict(stellar_offset_dex=0,concentration_offset_dex=0)])
        with patch("ddo154_column.halo_v2",return_value=np.full((7,1),100.)):
            out = archived_pressure(r,profile,anchors,grids)
            self.assertEqual(len(out["joint_pressure"]),2)
            scores["rotation_fixed_cov"]["halo"]["b"]["bends"]["nominal_nfw"] += .01
            with self.assertRaises(AssertionError):
                archived_pressure(r,profile,anchors,grids)
            scores["rotation_fixed_cov"]["halo"]["b"]["bends"]["nominal_nfw"] -= .01
            scores["circular"]["halo"]["a"]["free_scale"]["qumond"] += .01
            with self.assertRaises(AssertionError):
                archived_pressure(r,profile,anchors,grids)


class MixtureTest(unittest.TestCase):
    def test_interior_reversal_in_shape(self):
        from ddo154_mixture import grid_curves, subdivide
        u,v,z = np.diff(np.eye(7),axis=0)[::2]/np.sqrt(2.)
        cov = [np.eye(7),np.eye(7)+9*np.outer(u,u)-.9*np.outer(v,v)]
        observed = np.ones(7)
        q = 10**(np.sqrt(.6)*z/2)
        n = 10**((u+np.sqrt(.1)*v)/2)
        result = grid_curves([u,v],cov,observed,observed,q,n)
        # Shape gap = 1/(1+9t) + .1/(1-.9t) - .6. Both endpoints
        # are positive, yet the midpoint has the opposite ordering.
        self.assertTrue(np.all(result["shape"][[0,-1]]>0))
        halves = subdivide([result["shape"]],1)[0]
        self.assertTrue(np.all(halves[0,-1]<0))
        np.testing.assert_allclose(halves[0,-1],halves[1,0])
        self.assertTrue(np.all(result["bends"]>0))
        self.assertTrue(np.all(result["other_shape"]<0))
        with self.assertRaises(ValueError):
            grid_curves([u,u],cov,observed,observed,q,n)
        with self.assertRaises(ValueError):
            grid_curves([u,v],[cov[0],-cov[1]],observed,observed,q,n)

    def test_mixed_covariance_and_partial_pressure(self):
        from math import comb
        from ddo154_mixture import grid_curves, subdivide
        rng = np.random.default_rng(493)
        a = rng.normal(size=(2,7,7))
        cov = a @ a.transpose(0,2,1)+np.eye(7)
        vr,vc,q,n = rng.uniform(10,40,(4,7))
        w = synthetic_weights(np.arange(1.,8.))
        curves = grid_curves(w,cov,vr,vc,q,n)
        for t,f in ((.013,.284),(.487,.03),(.742,.99)):
            c = (1-t)*cov[0]+t*cov[1]
            v = vr*(vc/vr)**f
            den,gap = {},{}
            for name,rows in (("shape",np.diff(np.eye(7),axis=0)),("bends",w)):
                def loss(model):
                    y = rows @ (2*np.log10(v/model))
                    return y @ np.linalg.solve(rows@c@rows.T,y)
                gap[name] = loss(n)-loss(q)
                den[name] = np.linalg.det(rows@c@rows.T)/np.linalg.det(rows@cov[0]@rows.T)
            gap["other_shape"] = gap["shape"]-gap["bends"]
            den["other_shape"] = den["shape"]*den["bends"]
            for key,curve in curves.items():
                pieces = subdivide([curve],3)[0]
                index = int(t*8)
                x = t*8-index
                d = len(curve)-1
                coeff = pieces[index] @ [1-f,f]
                value = sum(comb(d,i)*(1-x)**(d-i)*x**i*y for i,y in enumerate(coeff))
                self.assertAlmostEqual(value/den[key],gap[key],places=11)


class PressureComponentTest(unittest.TestCase):
    def test_linear_drift_and_mixed_contrasts(self):
        from ddo154_column import shape_components
        r = np.arange(2.,9.)
        w = synthetic_weights(r)
        cov = .01*np.exp(-abs(r[:,None]-r[None,:]))
        q = 24+3*r
        n = 33+r+np.sin(r)
        vc = q*r**.08
        parts = shape_components(r,w,cov,q,n,q,vc)
        for key in ("curvature","bends","remainder"):
            self.assertAlmostEqual(parts[key]["rotation_gap2"],parts[key]["circular_gap2"])
        self.assertGreater(abs(parts["tilt"]["rotation_gap2"]-parts["tilt"]["circular_gap2"]),.01)
        rotated = shape_components(r,np.array([[1,2],[3,4]])@w,cov,q,n,q,vc)
        for key in parts:
            np.testing.assert_allclose(rotated[key]["change_by_ring"],parts[key]["change_by_ring"],atol=1.e-11)
        with self.assertRaisesRegex(ValueError,"Dependent"):
            shape_components(r,w[[0,0]],cov,q,n,q,vc)

    def test_pure_bend_reversal(self):
        from ddo154_column import shape_components
        r = np.arange(2.,9.)
        w = synthetic_weights(r)
        cov = .01*np.exp(-abs(r[:,None]-r[None,:]))
        n = 28+2*r
        q = n*10**(cov@w[0])
        parts = shape_components(r,w,cov,q,n,n,q)
        for key in ("tilt","curvature","remainder"):
            self.assertAlmostEqual(parts[key]["rotation_gap2"],0.)
            self.assertAlmostEqual(parts[key]["circular_gap2"],0.)
        self.assertLess(parts["bends"]["rotation_gap2"],0.)
        self.assertGreater(parts["bends"]["circular_gap2"],0.)


class ArchivedJointTest(unittest.TestCase):
    def test_archive_contract(self):
        from ddo154_column import archived_joint
        from rar_continuous_halo import transforms,dm_v2,halo_structure
        r = np.arange(1.,8.)
        w = synthetic_weights(r)
        obs = dict(speed_kms=20+r,cov_dex2={"unit":np.eye(7)})
        q = 23+r**2/4
        nominal = np.sqrt((10+r)**2+dm_v2(r,1.e10,*halo_structure(1.e10,0.)))
        scores = {k:dict(nominal_nfw=np.linalg.norm(t@(2*np.log10(obs["speed_kms"]/nominal))),
                         qumond=np.linalg.norm(t@(2*np.log10(obs["speed_kms"]/q))),
                         fitted_nfw=dict(lower=0.)) for k,t in transforms(w,np.eye(7)).items()}
        profile = dict(weights=w,scored_indices=list(range(7)),observations=dict(circular=obs),
                       settings=[dict(height_kpc=h,box_kpc=64,mesh=256,baryon_kms=10+r,
                           qumond_kms=q,scores=dict(circular=dict(test=dict(unit=scores)))) for h in (.2,.65)])
        anchors = dict(test=[dict(dmo_m200c_msun=m,stellar_offset_dex=i,concentration_offset_dex=0)
                             for i,m in enumerate((1.e10,2.e10))])
        result = archived_joint(r,profile,anchors,[(64,256)])
        self.assertEqual(len(result["settings"]),2)
        scores["full"]["fitted_nfw"]["lower"] = 1.e5
        with self.assertRaisesRegex(ValueError,"archived lower"):
            archived_joint(r,profile,anchors,[(64,256)])

    def test_archived_marginal_logic(self):
        from ddo154_column import archive_bounds
        fit = dict(lower=-2.,upper=2.)
        for pair,status in (((-.2,-.1),"strict_improvement"),((.01,.1),"excluded"),
                            ((-.2,.1),"unresolved")):
            out = archive_bounds({"full":(-1.,-.5),"bends":pair},fit,1.e10)
            self.assertEqual(out["status"],status)
            self.assertEqual(out["lower_constraint"],"bends")
        with self.assertRaisesRegex(ValueError,"contradicts"):
            archive_bounds({"full":(-1.,-.5),"bends":(.01,.1)},dict(lower=-1.,upper=0.),1.e10)
