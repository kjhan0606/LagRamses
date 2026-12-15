"""Analytic periodic modes and synthetic three-dimensional force samples."""
from pathlib import Path
import sys
import unittest

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"provenance/tools"))
from analyze_qumond_spherical_reference import (FOURPI, central_divergence,
                                                fourth_order_force, periodic_poisson)
from rar_zoom_field_split import project_in_place, ring_controls, sample_controls
from rar_zoom_source import forces


class Projection(unittest.TestCase):
    def test_oblique_wave_and_null_modes(self):
        n = 16
        xyz = np.indices((n,)*3)
        k = 2*np.pi*np.array([1,3,4])/n
        s = np.sin(k)
        wave = np.cos(np.einsum("i,ijkl->jkl",k,xyz))
        longitudinal = s[:,None,None,None]*wave
        transverse = np.cross(s,[2,0,1])[:,None,None,None]*wave
        field = longitudinal+transverse+2.
        for mode in np.ndindex(2,2,2):
            field += (-1.)**np.einsum("i,ijkl->jkl",mode,xyz)
        project_in_place(field,.4)
        np.testing.assert_allclose(field,longitudinal,atol=1.e-14)

    def test_pure_gradient_stencil_response(self):
        # A pure x gradient has no transverse correction. The actual
        # divergence, Poisson and gradient stencils still filter this mode.
        n,dx = 16,.6
        for m in (1,2,4):
            k = 2*np.pi*m/n
            u = np.zeros((3,n,n,n))
            u[0] = np.cos(k*np.arange(n))[:,None,None]
            projected = u.copy()
            project_in_place(projected,dx)
            np.testing.assert_allclose(projected,u,atol=1.e-14)
            actual = fourth_order_force(periodic_poisson(-central_divergence(u,dx)/FOURPI,dx),dx)
            transfer = np.sin(k)*(8*np.sin(k)-np.sin(2*k))/(24*np.sin(k/2)**2)
            np.testing.assert_allclose(actual,u*transfer,atol=1.e-14)

    def test_orthogonal_and_idempotent(self):
        raw = np.random.default_rng(371).normal(size=(3,12,12,12))
        p = raw.copy()
        project_in_place(p,.25)
        residual = raw-p
        np.testing.assert_allclose(central_divergence(residual,.25),0.,atol=3.e-14)
        self.assertLess(abs(np.mean(p*residual)),1.e-14)
        project_in_place(residual,.25)
        np.testing.assert_allclose(residual,0.,atol=5.e-15)

    def test_median_after_vector_addition(self):
        b = np.array([[1.,3.,9.],[-1.,0.,-2.]])*1.e-11
        extra = np.array([[10.,3.,0.],[1.,2.,3.]])*1.e-11
        out = ring_controls(b,dict(local_vector=extra,without_null=extra,longitudinal=extra))["median_m_s2"]
        self.assertAlmostEqual(out["local_vector"][0]/1.e-11,9.)
        self.assertAlmostEqual(out["scalar"][0]/3.e-11,.5+np.sqrt(.25+4.))
        self.assertIsNone(out["scalar"][1])

    def test_null_modes_do_not_count_as_transverse(self):
        n = 8
        i,j,k = np.indices((n,)*3)
        # All components have constant absolute value, so simple nu is
        # constant. One mode is null, one transverse and one longitudinal.
        wave = np.where(i%4<2,1.,-1.)
        null = (-1.)**(i+j)
        g = np.stack((wave,wave,null))
        out = sample_controls(g,.75,2*np.sqrt(3.),np.copy)
        zero = np.zeros_like(wave)
        np.testing.assert_allclose(out["local_vector"],[wave,wave,null],atol=1.e-14)
        np.testing.assert_allclose(out["without_null"],[wave,wave,zero],atol=1.e-14)
        np.testing.assert_allclose(out["longitudinal"],[wave,zero,zero],atol=1.e-14)

    def test_unchanged_physical_forces_on_tilted_disc(self):
        n = 16
        b,d = np.zeros((2,n,n,n))
        b[8,8,8],b[7,9,8] = 1.e9,1.e8
        d[8,8,8] = 2.e9
        meta = dict(cell_kpc=.25,center_grid=[7.8,8.,8.],mesh=n)
        args = b,d,meta,[.5,.75,1.],[0,1,1],[1,0,0]
        heights = [-.25,0.,.25]
        baseline = forces(*args,heights=heights)
        split = forces(*args,heights=heights,field_split=True)
        profiles = split.pop("field_split")["median_m_s2"]
        self.assertEqual(split,baseline)
        self.assertGreater(np.max(abs(np.subtract(profiles["local_vector"],profiles["longitudinal"]))),1.e-15)
        self.assertEqual(profiles,forces(*args,field_split=True)["field_split"]["median_m_s2"])
