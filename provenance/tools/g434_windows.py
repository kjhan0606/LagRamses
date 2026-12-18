"""Cell-centred finite volume windows and uncentred moments."""
import numpy as np


def sphere(r, u, samples):
    # Cell-centred aperture. Integrate lengths in z at x,y subcell midpoints.
    w = np.zeros((len(u),)*3)
    xy = (u[:, None] + (np.arange(samples)+.5)/samples-.5)**2
    for x2 in xy.T:
        for y2 in xy.T:
            z = np.sqrt(np.maximum(r*r-x2[:, None]-y2, 0))[..., None]
            w += np.maximum(0, np.minimum(z, u+.5)-np.maximum(-z, u-.5))
    w /= samples**2
    err = w.sum()/(4*np.pi*r**3/3)-1
    assert abs(err) < .01
    return w/w.sum(), err


def rms(x):
    return np.sqrt(np.mean(x*x))


def statistics(q, n):
    a, b = rms(q), rms(n)
    return dict(q_rms=a, comparison_rms=b, ratio=a/b, difference_rms=rms(q-n),
                correlation=np.mean(q*n)/(a*b), opposite_fraction=np.mean(q*n < 0))
