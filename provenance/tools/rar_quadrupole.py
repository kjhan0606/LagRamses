"""Three-dimensional positive halo quadrupoles on constant-density shells."""
import numpy as np

CAP=.30


def basis(r,den,n):
    # den = d(GM)/d(r^3). The first sphere and the exterior remain spherical.
    zone=np.array_split(np.arange(1,len(r)),n)
    kernel=[]
    for ids in zone:
        def moments(x):
            lo=r[ids-1]
            hi=r[ids]
            split=np.clip(x[:,None],lo,hi)
            inside=((split**5-lo**5)@den[ids])/5
            outside=np.log(hi/split)@den[ids]
            return inside,outside
        def potential(x):
            i,o=moments(x)
            return -.6*(i/x**3+o*x**2)
        i,o=moments(r)
        radial=.6*(-3*i/r**4+2*o*r)
        tangent=-2j*potential(r)/r
        # Check the derivative away from density jumps, including the source region.
        x=(r[1:]+r[:-1])/2
        a,b=moments(x)
        h=1.e-5
        np.testing.assert_allclose((potential(x-h)-potential(x+h))/(2*h),
            .6*(-3*a/x**4+2*b*x),rtol=1.e-7,atol=1.e-6)
        kernel.append(np.stack((radial,tangent)))
    return np.stack(kernel,axis=-1)


def fit(B,target):
    a=B.reshape(-1,B.shape[-1])
    b=target.ravel()
    # Complex least squares with one closed disc per radial zone.
    L=np.linalg.norm(a,2)**2
    x=np.zeros(a.shape[1],complex)
    for _ in range(10000):
        z=x-(a.conj().T@(a@x-b))/L
        nxt=z/np.maximum(1,abs(z)/CAP)
        if max(abs(nxt-x))<1e-12:
            break
        x=nxt
    else:
        raise ArithmeticError("Quadrupole fit failed to converge")
    assert max(abs(x))<=CAP+1e-12
    grad=a.conj().T@(a@x-b)
    gap=np.real(np.vdot(grad,x))+CAP*abs(grad).sum()
    assert abs(gap)<1.e-8*np.vdot(b,b).real
    return x
