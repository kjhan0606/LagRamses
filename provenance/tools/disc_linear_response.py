"""Finite-time response in a cold disc on a prescribed circular background."""
import numpy as np

MYR = 31557600. * 1.e6
RATE = MYR * 1.e5 / 3.0856775814913673e21  # (km/s)/kpc to Myr^-1


def response(f, omega, shear, t):
    """Integrate the linearized Euler equations along unperturbed characteristics.

    f has Fourier coefficients of physical accelerations in km/s per Myr.
    u and v are Eulerian perturbations at fixed radius in km/s.
    """
    k = np.sqrt(2*omega*shear)
    assert np.all(k > 0)
    m = np.arange(f.shape[1])
    def integral(w):
        phase = .5*t*w
        return t*np.sinc(phase/np.pi)*np.exp(-1j*phase)
    lo = integral(omega[:, None]*m-k[:, None])
    hi = integral(omega[:, None]*m+k[:, None])
    c, s = (lo+hi)/2, (lo-hi)/(2j*k[:, None])
    a, b = f[..., 0], f[..., 1]
    return np.stack((c*a+2*omega[:, None]*s*b, c*b-shear[:, None]*s*a), axis=-1)
