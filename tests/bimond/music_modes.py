"""From a periodic MUSIC white-noise cache to linear BIMOND initial amplitudes.

The cache contains discrete white samples in XYZ order, not cell averages of
a smooth fluid. Coefficients refer to the box corner, and use the forward
DFT divided by the number of samples. Transfer rows supply the response to
unit noise at this resolution. No density window or power spectrum is assumed.
"""
from dataclasses import dataclass
from pathlib import Path
import struct

import numpy as np


def read_periodic(path, n):
    """Open only a full cubic double-precision MUSIC base mesh."""
    path = Path(path)
    if type(n) is not int or n < 4 or n & (n-1):
        raise ValueError("Expected a power-of-two base mesh")
    with path.open("rb") as handle:
        if handle.read(12) != struct.pack("<3I", n, n, n) or path.stat().st_size != 12+8*n**3:
            raise ValueError("Expected a complete XYZ f64 cache at the specified resolution")
    return np.memmap(path, mode="r", dtype="<f8", offset=12, shape=(n,n,n))


@dataclass(frozen=True)
class NoiseModes:
    xyz: np.ndarray
    coefficient: np.ndarray

    @property
    def shell(self):
        return np.sum(self.xyz.astype(np.int64)**2, axis=1)

    def attach(self, transfer):
        """Attach signed real (Psi,U,D,W) per shell, without extrapolation.

        A single source drives all four components. Independent random
        sources require separate calls and linear superposition.
        """
        keys, lookup = np.unique(self.shell, return_inverse=True)
        if any(int(k) not in transfer for k in keys):
            raise ValueError("Missing transfer for a populated shell")
        rows = np.asarray([transfer[int(k)] for k in keys])
        if rows.shape != (len(keys),4) or rows.dtype.kind not in "fiu" or not np.isfinite(rows).all():
            raise ValueError("Expected four finite real transfer values per shell")
        if not np.isfinite(self.coefficient).all():
            raise ValueError("Nonfinite Fourier coefficient")
        with np.errstate(over="raise", invalid="raise"):
            states = 2*abs(self.coefficient[:,None])*rows[lookup].astype(float)
        if np.any((rows[lookup]!=0) & (self.coefficient[:,None]!=0) & (states==0)):
            raise FloatingPointError("Lost a nonzero mode to underflow")
        return self.xyz.copy(), np.angle(self.coefficient), states


def decompose(samples, mesh, radius, origin=(0,0,0)):
    """Select a sphere, one coefficient per conjugate pair, no DC or Nyquist.

    origin is the lower corner of sample cell (0,0,0), in base-grid cells
    relative to the requested frame. Use zero inside the shifted MUSIC box.
    """
    array = np.asarray(samples)
    n = len(array) if array.ndim else 0
    if array.shape != (n,n,n) or array.dtype.kind != "f" or not np.isfinite(array).all():
        raise ValueError("Invalid real noise cube")
    if type(radius) is not int or type(mesh) is not int or not 1 <= radius < min(n,mesh)/2:
        raise ValueError("Require a positive integer radius below both Nyquist limits")
    origin = np.asarray(origin)
    if origin.shape != (3,) or origin.dtype.kind not in "iu":
        raise ValueError("Expected an integer XYZ cell offset")
    u = np.arange(-radius,radius+1,dtype=np.int32)
    v = np.stack(np.meshgrid(u,u,u,indexing="ij"),axis=-1).reshape(-1,3)
    first = v[np.arange(len(v)),np.argmax(v!=0,axis=1)]
    xyz = v[(first>0) & (np.sum(v.astype(np.int64)**2,axis=1)<=radius**2)]
    # Real FFT reduces x, so signed y and z use periodic array indexing.
    spectrum = np.fft.rfftn(array, axes=(2,1,0), norm="forward")
    center = (origin % n + .5)/n
    coeff = spectrum[tuple(xyz.T)] * np.exp(-2j*np.pi*(xyz @ center))
    return NoiseModes(xyz, coeff)
