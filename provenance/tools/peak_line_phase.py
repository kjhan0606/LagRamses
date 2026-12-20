"""Moment errors from assigning a Gaussian line to finite channel centres."""
import numpy as np
from scipy.special import ndtr


def coefficients(v, sigma, dv):
    """Complex amplitudes for the periodic rounding error, before shifting bins."""
    assert np.isfinite(v).all() and sigma.min()>0 and dv>0
    # Bound the tail by a geometric series. Every term beyond the last
    # included harmonic contributes less than 1e-20 km/s in total.
    beta = .5*(2*np.pi*sigma.min()/dv)**2
    n = 1
    while dv/np.pi*np.exp(-beta*n*n)/(n*(-np.expm1(-beta*(2*n+1))))>1.e-20:
        n += 1
        if n>256:
            raise ValueError("Unresolved thermal width")
    for k in range(1,n):
        rate = 2*np.pi*k/dv
        yield (-1)**k*dv/(np.pi*k)*np.exp(-.5*(rate*sigma)**2 + 1j*rate*v)


def verify():
    width = np.array([.33,.57,1.,1.2])
    v = np.array([-10.3,.1,5.,8.1])
    for dv in (.25,1.,2.,4.):
        for offset in (0.,.07,.25,.71):
            ch = dv*(np.arange(-150,151)+offset)
            prob = ndtr((ch+.5*dv-v[:,None])/width[:,None])-ndtr((ch-.5*dv-v[:,None])/width[:,None])
            exact = prob@ch-v
            series = np.zeros_like(v)
            for k,term in enumerate(coefficients(v,width,dv),1):
                series += (term*np.exp(-2j*np.pi*k*offset)).imag
            np.testing.assert_allclose(exact,series,atol=1.e-13,rtol=0.)
    return True


def phase_error(xyz, velocity, sigma, mass, dv, split, span=0.):
    pos = mass>0
    w = mass[pos]
    w /= w.sum()
    x = xyz[pos]
    x = (x-w@x)*w[:,None]
    # With a shared velocity grid all views have one common bin offset.
    # For independent offsets the off-diagonal cross terms vanish.
    amp = []
    scatter = 0.
    for k,term in enumerate(coefficients(velocity[pos],sigma[pos,None],dv),1):
        # Fourier transform of the uniform velocity interval across the cell.
        c = (x.T@term)*np.sinc(k*span/dv)
        amp.append(split(c)["j"])
        c[np.diag_indices(3)] = 0
        scatter += (abs(c)**2).sum()/2
    if not amp:
        return dict(harmonics=0, shared_rms=0., independent_rms=0., envelope=0.,
                    bias_at_zero=np.zeros(3))
    a = np.stack(amp)
    rms = np.sqrt(np.sum(abs(a)**2)/2)
    # Independent finite sum over a full period also checks orthogonality.
    phase = np.arange(4*len(a)+1)/(4*len(a)+1)
    v = (np.exp(-2j*np.pi*phase[:,None]*np.arange(1,len(a)+1))@a).imag
    np.testing.assert_allclose(np.sqrt(np.mean(np.sum(v*v,axis=1))),rms,rtol=1.e-12,atol=1.e-22)
    return dict(harmonics=len(a),shared_rms=rms,independent_rms=np.sqrt(scatter),
                envelope=np.linalg.norm(a,axis=1).sum(),bias_at_zero=v[0])
