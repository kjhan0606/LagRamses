from unittest import TestCase

import numpy as np

from paired_growth import at,modes,norm,projection,score,BRANCHES,TARGETS


class Growth(TestCase):
    def test_initial_mass_crosscheck(self):
        from paired_growth import initial_mass_crosscheck
        cells=np.zeros((4544,5))
        cells[:4032,1]=4
        cells[4032:,1]=5
        cells[:,3]=1.
        self.assertEqual(initial_mass_crosscheck(cells,4,1.),(1.,1.))
        with self.assertRaises(AssertionError):
            initial_mass_crosscheck(cells,4,1.+1.e-13)
        with self.assertRaises(ValueError):
            initial_mass_crosscheck(cells[:-1],4,1.)
        with self.assertRaises(ValueError):
            initial_mass_crosscheck(cells[::-1],4,1.)
        cells[0,3]=0
        with self.assertRaises(ValueError):
            initial_mass_crosscheck(cells,4,1.)

    def test_bracket(self):
        a=np.array([.02,.021,.023])
        got,j,w=at(a,np.column_stack((a,-a)),.022)
        np.testing.assert_allclose(got,[.022,-.022])
        self.assertAlmostEqual(w,.5)
        self.assertEqual(j,2)
        for invalid in (.019,.025):
            with self.assertRaises(ValueError):
                at(a,a,invalid)
        with self.assertRaises(ValueError):
            at(a[::-1],a,.022)

    def test_modes(self):
        x,y,z=np.indices((16,16,16))*2*np.pi/16
        f=modes(1.+np.cos(x)+3*np.sin(4*y)+2*np.cos(7*z)+.55*np.cos(8*x))
        self.assertEqual(len(f["0_7"]),1418)
        for k,amp in zip(("0_3","3_5","5_7"),(1,3,2)):
            self.assertAlmostEqual(norm(f[k]),amp/np.sqrt(2))
        self.assertAlmostEqual(projection(-f["0_7"],f["0_7"]),-1.)
        self.assertAlmostEqual(norm(f["0_7"])**2,7.)

    def test_gas_pair(self):
        fields={}
        vec=np.array([1j,-1j])
        for branch,amp in zip(BRANCHES,(4.,1.,2.)):
            for suffix in ("","_half","_flat"):
                name=branch+suffix
                if name=="lcdm_half":
                    name="half"
                fields[name]={49.:{"band":vec},**{z:{"band":amp*vec} for z in TARGETS}}
        out=score(fields)[-1]
        self.assertAlmostEqual(out["Q_minus_N_seed_projection"],1.)
        self.assertAlmostEqual(out["Q_over_LCDM_baryons"],.5)
        self.assertEqual(out["relative_QN_change_vs_half"],0.)
        fields["qumond"][49.]["band"]=-vec
        with self.assertRaises(AssertionError):
            score(fields)
