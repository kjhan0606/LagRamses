"""Independent geometric and mass controls for a tilted-ring source."""
import numpy as np
from ngc1672_warp import tilt,warped_positions,midplane_height,add_disc,sample_warp,I0

r=np.array([120.,152.,184.,200.])
np.testing.assert_allclose(tilt(r,.35),np.deg2rad([0,.35,0,0]),atol=1e-15)
x=np.array([[0.,80.,120.,150.,0.],[120.,150.,-100.,10.,0.]])
for a in (0.,-.35,.35,.75,1.):
    y=warped_positions(x,a)
    assert np.isfinite(y).all()
    if a==0:np.testing.assert_array_equal(y,x)
    # Independently recover the sky minor coordinate after the relative tilt.
    intrinsicy=y[1].copy()
    for _ in range(20):intrinsicy=y[1]/np.cos(tilt(np.hypot(y[0],intrinsicy),a))
    np.testing.assert_allclose(intrinsicy*np.cos(I0+tilt(np.hypot(y[0],intrinsicy),a)),
                               x[1]*np.cos(I0),rtol=1e-13,atol=1e-11)
n=64;box=64.;scale=.125
plane=np.zeros((n,n));plane[n//2,n//2]=3.;plane[n//2+3,n//2-2]=7.
for a in (0.,-.35,.35,.75,1.):
    rho=np.zeros((n,n,n))
    z=add_disc(rho,plane,.3,box,scale,a,1.)
    np.testing.assert_allclose(rho.sum(),plane.sum(),rtol=1e-11)
    np.testing.assert_allclose(rho.sum(axis=2),plane,rtol=1e-11,atol=1e-13)
    if a==0:assert not z.any()
# A constant force has the expected analytic projection at every warped ring.
f=np.empty((3,n,n,n));f[0]=1.;f[1]=2.;f[2]=3.
rk=np.array([15.,19.,23.])
for a in (0.,-.35,.35,.75,1.):
    values=sample_warp(f,rk,box,scale,a,1.)
    angle=tilt(rk/scale,a)
    expected=-(np.cos(angle)*2+np.sin(angle)*3)
    np.testing.assert_allclose(values[0,:,16],expected,rtol=1e-14)
print('PASS: warped projection, bounded tilt, mass conservation and analytic force sampling')
from ddo154_fixed_field import disc_plane_force_components,KPC_CM
rng=np.random.default_rng(44)
field=rng.normal(size=(3,n,n,n))
old=np.stack(disc_plane_force_components(field,rk,{'unit_length_cm':box*KPC_CM}))
new=sample_warp(field,rk,box,scale,0.,1.)
np.testing.assert_allclose(new,old,rtol=1e-12,atol=1e-12)
print('PASS: zero-warp samples reproduce the established planar interpolator')
# The exact integrated exponential profile reproduces the original vertical stencil.
rho=np.zeros((n,n,n))
add_disc(rho,plane,.3,box,scale,0.,1.)
z=np.abs(np.arange(n)-(n-1)/2)-.5
w=.5*np.exp(-z*(box/n)/.3)*(-np.expm1(-(box/n)/.3))
expected=plane[:,:,None]*w
# The 30-height cutoff omits an exponential tail of at most exp(-30),
# with a separate allowance for floating-point summation.
tail_bound=plane.max()*np.exp(-30)
np.testing.assert_allclose(rho,expected,rtol=1e-11,atol=tail_bound)
assert np.abs(rho-expected).sum() <= plane.sum()*(2*np.exp(-30)+100*np.finfo(float).eps)
print('PASS: planar vertical stencil agrees within the exponential-tail bound')
