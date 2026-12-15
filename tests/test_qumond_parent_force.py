import unittest
import numpy as np

from qumond_parent_force import measure,regions,sample,uniform


class Force(unittest.TestCase):
    def test_plane_wave(self):
        # A 1-D periodic cosine has antisymmetric face forces and zero mean boost flux.
        n = 16
        angle = 2*np.pi*(np.arange(n)+.5)/n
        p,amp,a0 = .7,.1,.03
        field = np.broadcast_to(1+amp*np.cos(angle),(n,n,n))
        newton,mond = uniform(field,p,a0)
        face = -p*amp*np.sin(2*np.pi*np.arange(1,n+1)/n)/(2*n*np.sin(np.pi/n))
        face[[n//2-1,n-1]]=0.
        boosted = face/2+np.sign(face)*np.sqrt(face**2/4+a0*abs(face))
        for cube,ref in ((newton,face),(mond,boosted)):
            np.testing.assert_allclose(cube[0,0,:,0],.5*(ref+np.roll(ref,1)),atol=2.e-10)
            np.testing.assert_allclose(cube[...,1:],0.,atol=1.e-15)
        flat = uniform(np.ones_like(field),p,a0)
        np.testing.assert_array_equal(flat,np.zeros_like(flat))

    def test_periodic_covariance(self):
        rng = np.random.default_rng(8)
        rho = 1+.02*rng.normal(size=(12,)*3)
        for a,b in zip(uniform(rho,1.,.1),uniform(np.roll(rho.T,2,0),1.,.1)):
            np.testing.assert_allclose(np.roll(a.transpose(2,1,0,3)[...,::-1],2,0),b,atol=1.e-14)
        a,b = uniform(rho,1.,0.)
        np.testing.assert_array_equal(a,b)

    def test_interface(self):
        parts = []
        for lev in (4,5):
            n = 2**lev
            xyz = (np.indices((n,)*3).reshape(3,-1).T+.5)/n
            xyz = xyz[(np.max(abs(xyz-.5),axis=1)<.125)==(lev==5)]
            parts.append(np.column_stack((np.zeros(len(xyz)),np.full(len(xyz),lev),xyz,np.full(len(xyz),1/n))))
        rows = np.vstack(parts)
        masks = regions(rows)
        self.assertEqual(masks["coarse_face"].sum(),6*4**2)
        self.assertEqual(masks["fine_face"].sum(),8**3-6**3)
        np.testing.assert_array_equal(sum(v.astype(int) for k,v in masks.items() if k!="all"),1)
        z,y,x = (np.indices((64,)*3)+.5)/64
        val = sample(np.stack((x,y,z),axis=-1),rows)
        np.testing.assert_array_equal(val,rows[:,2:5])
        stats = measure(-val,val,rows[:,5]**3)
        self.assertAlmostEqual(stats["relative_rms"],2.)
        self.assertAlmostEqual(stats["cosine"],-1.)

    def test_continuum_oblique_wave(self):
        from qumond_parent_force import spectral_newtonian,spectral_leaves
        p = .64
        def wave(n):
            z,y,x = (np.indices((n,)*3)+.5)/n
            density = np.ones_like(x)
            center = np.zeros(x.shape+(3,))
            avg = np.zeros_like(center)
            for k in ([2,-3,5],[0,4,-1],[0,0,7],[-1,1,0]):
                window = np.prod(np.sinc(np.array(k)/n))
                phase = 2*np.pi*(k[0]*x+k[1]*y+k[2]*z)+.23
                density += .01*window*np.cos(phase)
                force = -.01*p*np.sin(phase)[...,None]*k/(2*np.pi*np.dot(k,k))
                center += force
                avg += force*window
            return density,center,avg
        fields = spectral_newtonian(wave(64)[0],p)
        leaves = []
        for n in (16,32):
            _,center,avg = wave(n)
            np.testing.assert_allclose(fields[n]["center"],center,atol=2.e-16)
            np.testing.assert_allclose(fields[n]["average"],avg,atol=2.e-16)
            leaves.append([0,np.log2(n),2.5/n,4.5/n,7.5/n,1/n])
        result = spectral_leaves(fields,np.array(leaves))
        for name in ("average","center"):
            np.testing.assert_array_equal(result[name],[fields[n][name][7,4,2] for n in (16,32)])

    def test_alias_rejected(self):
        from qumond_parent_force import spectral_newtonian
        n = 64
        source = np.broadcast_to(1+.1*(-1.)**np.arange(n),(n,)*3)
        with self.assertRaises(AssertionError):
            spectral_newtonian(source,1.)
        flat = spectral_newtonian(np.ones((32,)*3),1.)
        np.testing.assert_array_equal(flat[16]["average"],0.)

    def test_longitudinal_diagonal_and_transverse(self):
        from qumond_parent_force import longitudinal
        n = 16
        z,y,x = np.indices((n,)*3)
        phase = np.sin(2*np.pi*(x-2*y+3*z)/n+.1)[...,None]
        gradient = phase*[1,-2,3]
        transverse = phase*[2,1,0]
        alternating = (-1.)**z[...,None]*[1,1,1]
        np.testing.assert_allclose(longitudinal(gradient+transverse+alternating+3.),gradient,atol=2e-14)

    def test_spectral_qumond_plane(self):
        from qumond_parent_force import spectral_gap
        n = 32
        a0 = .034
        f = np.zeros((n,n,n,3))
        f[...,0] = np.sin(2*np.pi*(np.arange(n)+.5)/n)
        expected = np.sign(f)*np.sqrt(.25*f*f+a0*abs(f))-.5*f
        np.testing.assert_allclose(spectral_gap(f,a0),expected,atol=1.e-14)
        np.testing.assert_array_equal(spectral_gap(f,0.),0.)
        np.testing.assert_array_equal(spectral_gap(f*0,a0),0.)


class Boundary(unittest.TestCase):
    def test_wrapped_slab(self):
        from qumond_parent_force import interface_faces,interface_residual
        for axis in range(3):
            rows = []
            for level in (4,5):
                n = 2**level
                xyz = (np.indices((n,)*3).reshape(3,-1).T+.5)/n
                xyz = xyz[(xyz[:,axis]<.25)==(level==5)]
                rows.append(np.column_stack((np.zeros(len(xyz)),np.full(len(xyz),level),xyz,np.full(len(xyz),1/n))))
            leaves = np.vstack(rows)
            np.random.default_rng(42).shuffle(leaves)
            faces = interface_faces(leaves)
            c,f,normal = faces
            self.assertEqual(len(c),2*32**2)
            self.assertTrue(np.all(np.unique(c,return_counts=True)[1]==4))
            delta = (leaves[f,2:5]-leaves[c,2:5]+.5)%1-.5
            np.testing.assert_allclose((delta*normal).sum(axis=1),1.5/32)
            reference = leaves[:,2:5]*4
            shifted = reference+2
            self.assertEqual(interface_residual(faces,shifted,reference)["jump_rms"],0.)
            shifted[f] += 3*normal
            shifted[f,(axis+1)%3] -= 4
            result = interface_residual(faces,shifted,reference)
            self.assertEqual(result["normal_mean"],3.)
            self.assertEqual(result["normal_rms"],3.)
            self.assertEqual(result["tangent_rms"],4.)
            self.assertEqual(result["maximum_jump"],5.)
            self.assertEqual(result["jump_rms"],5.)
            with self.assertRaises(ValueError):
                interface_faces(leaves[:-1])
            with self.assertRaises(ValueError):
                interface_faces(np.vstack((leaves,leaves[0])))
