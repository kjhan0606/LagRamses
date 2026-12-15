"""Connect the isolated CPU pressure operation to the zoom ring estimator."""
import unittest
import numpy as np

from test_g434_jeans_boost import fixture
from rar_zoom_gas_rotation import gas_rings

DRIVER = """
program ring
 use amr_commons
 use hydro_commons
 implicit none
 integer :: i,j
 real(dp) :: phi
 do j=0,3
    uold=0
    uold(:,1)=1
    do i=1,8
       phi=acos(-1.d0)*real(i-1,dp)/4.d0
       uold(i,2)=-2.d0*sin(phi)
       uold(i,3)=2.d0*cos(phi)+real(j,dp)
       uold(i,5)=.5d0+.5d0*sum(uold(i,2:4)**2)
    enddo
    call enforce_eeos_after_sink
    do i=1,8
       write(*,'(A,2I4,5(1X,ES25.16E3))') 'GAS',j,i,uold(i,1:5)
    enddo
 enddo
end program
"""


def ring_speed(state,boost):
    phi = np.arange(8)*np.pi/4
    normal = np.array([0.,0.,1.])
    radial = np.column_stack((np.cos(phi),np.sin(phi),np.zeros(8)))
    tangent = np.cross(normal,radial)
    # Repeat the same pattern at three radii for the pressure stencil.
    state = np.tile(state,(3,1))
    rho = state[:,0]
    v = state[:,1:4]/rho[:,None]
    p = (state[:,4]-.5*np.sum(state[:,1:4]*v,axis=1))*2/3
    gas = rho,v,p,5/3
    ring = gas_rings(gas,1.,[0.,boost,0.],np.arange(1.,4.),radial,tangent,
                     normal,np.ones((1,3,8))*1e-10)[1]
    return ring["mean_vphi_km_s"]


class Rotation(unittest.TestCase):
    def test_ring(self):
        phi = np.arange(8)*np.pi/4
        for thermal in (False,True):
            patches = ["ledger","proper"]+(["thermal"] if thermal else [])
            rows = fixture(patches,DRIVER)
            self.assertEqual(len(rows),36)
            for j in range(4):
                self.assertEqual(rows[9*j][4:6],["8","0"])
                observed = np.array([row[3:] for row in rows[9*j+1:9*j+9]],float)
                initial = np.column_stack((np.ones(8),-2*np.sin(phi),2*np.cos(phi)+j,
                                           np.zeros(8),2.5+2*j*np.cos(phi)+.5*j*j))
                self.assertAlmostEqual(ring_speed(initial,j),2.)
                measured = ring_speed(observed,j)
                # Analytic tangential projection in the original galaxy frame.
                speed2 = 4+j*j+4*j*np.cos(phi)
                factor = np.sqrt(np.maximum(0,1-1/np.maximum(speed2,1)))
                target = np.mean(factor*(2+j*np.cos(phi))-j*np.cos(phi))
                self.assertAlmostEqual(measured,2. if thermal else target,places=7)
                if not thermal and j==0:
                    self.assertAlmostEqual(measured,np.sqrt(3.))
