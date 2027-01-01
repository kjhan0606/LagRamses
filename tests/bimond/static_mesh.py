"""Frozen high-k BIMOND source-to-face map on a periodic ordinary-coordinate mesh.

The source is the perturbation in coordinate mass per coordinate volume in
the lagCAMB action convention. No density contrast or transfer function is
inferred. Only the derivative-principal response on the supplied slice is used.
"""
import ctypes
import json
import sys
from pathlib import Path

import numpy as np
from scipy import fft

sys.path.insert(0, str(Path(__file__).resolve().parent))
from bimond_plane import FrozenPlane
from chart_cells import divergence


def response(parameters):
    """Map coordinate mass waves to the divergence of acceleration in the common chart."""
    model = FrozenPlane(parameters)
    a, b, x = (float(parameters[name]) for name in ("a", "b", "X"))
    # Unit-box coordinates and d tau = dt/a^2 for BOTH sectors.
    return a**4 * np.diag([1/a**2, (x/b)**2]) @ model.linear_response()


def faces(mass, matrix, *, stencil=False):
    """Convert cell averages to upper face averages in xyz order. Grid order is zyx."""
    n = len(mass)
    if (mass.shape != (n,n,n,2) or n < 4 or matrix.shape != (2,2)
            or not np.isfinite(mass).all() or not np.isfinite(matrix).all()
            or np.iscomplexobj(mass) or np.iscomplexobj(matrix)):
        raise ValueError("Expected real finite sector fields and response")
    modes = np.rint(fft.fftfreq(n)*n)
    waves = np.meshgrid(modes, modes, modes, indexing="ij", sparse=True)[::-1]
    k = [2*np.pi*m for m in waves]
    windows = [np.sinc(m/n) for m in waves]
    dk = [v*w for v,w in zip(k, windows)]
    denom = sum(v**2 for v in (dk if stencil else k))
    denom[0,0,0] = 1.
    out = np.empty((n,n,n,2,3))
    # A constant offset has no periodic solution. Nyquist cell samples
    # cannot recover both phases on the staggered mesh.
    for field in np.moveaxis(mass, -1, 0):
        coeff = fft.fftn(field)
        floor = 1.e-12*np.max(np.abs(coeff))
        if abs(coeff[0,0,0]) > floor:
            raise ValueError("Nonzero mean coordinate source")
        if n % 2 == 0 and any(np.max(abs(np.take(coeff,n//2,axis=i))) > floor for i in range(3)):
            raise ValueError("Unresolved Nyquist mode")
    for sector in range(2):
        rhs = fft.fftn(mass @ matrix[sector])
        rhs[0,0,0] = 0
        if n % 2 == 0:
            rhs[n//2,:,:] = rhs[:,n//2,:] = rhs[:,:,n//2] = 0
        for i in range(3):
            numerator = dk[i] if stencil else k[i]/windows[i]
            result = fft.ifftn(rhs*(-1j*numerator*np.exp(.5j*k[i]/n))/denom)
            if np.max(abs(result.imag)) > 1.e-12*np.max(abs(result.real)):
                raise ArithmeticError("Non-real acceleration")
            out[...,sector,i] = result.real
    return out


def reference(n, archive, a):
    """Project independent archived acceleration rows using lagRamses Fortran."""
    modes = np.array([[1,0,0],[6,-8,0],[0,6,8],[-8,0,6],[8,6,0]], np.int32)
    weights = 1.e-6*np.array([[1.,1.],[1.,0.],[0.,1.],[1.,1.],[1.,-1.]])
    phases = np.array([.31,-.72,1.18,.24,-1.57])
    box = 2*np.pi/100.
    rows = {s["wave"]: s for s in archive["samples"]}
    assert set(rows) == {100,1000}
    amp = np.zeros((len(modes),2,3))
    for j,(mode,source) in enumerate(zip(modes,weights)):
        norm = np.linalg.norm(mode)
        row = rows[100*norm]
        assert row["numerical_rank"] == 6
        exact = np.asarray(row["static_coordinate_acceleration_sine_coefficient"],float)
        # Use the Fortran count slot as a linear cosine projector for mu.
        # The associated displacement slot is not a particle displacement.
        amp[j,:,0] = -source/(2*np.pi*norm)
        amp[j,:,2] = a**4/box * (exact @ source)
    native = ctypes.CDLL(str(Path("chart.so").resolve())).bimond_chart_fields_at
    integer = np.ctypeslib.ndpointer(dtype=np.int32, flags="C_CONTIGUOUS")
    real = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
    native.argtypes = [ctypes.c_int]*3+[integer]*2+[real]*3
    native.restype = ctypes.c_int
    src = np.empty((n**3,2))
    field = np.empty((n**3,2,3))
    for i in range(0,n**3,65536):
        s = slice(i,min(n**3,i+65536))
        idx = np.stack(np.unravel_index(np.arange(s.start,s.stop),(n,n,n))[::-1],axis=-1).astype(np.int32)
        values = np.empty((len(idx),2,10))
        if native(n,len(idx),len(modes),idx,modes,phases,amp,values):
            raise RuntimeError("Native chart rejected test waves")
        src[s] = values[:,:,0]
        field[s] = values[:,:,7:10]
    return src.reshape(n,n,n,2), field.reshape(n,n,n,2,3)


def compare(n):
    p = json.loads(Path("case_00.json").read_text())["parameters"]
    archive = json.loads(Path("static_response.json").read_text())
    assert archive["candidate"] == 0 and float(p["a"]) == 1.
    matrix = response(p)
    for sample in archive["samples"]:
        ref = np.array(sample["static_coordinate_acceleration_sine_coefficient"],float)
        np.testing.assert_allclose(matrix, sample["wave"]*ref, rtol=0., atol=2.e-12)
    mass, exact = reference(n, archive, float(p["a"]))
    report = dict(n=n, response=matrix.tolist(), common=(matrix @ np.ones(2)).tolist())
    for method in ("spectral","nearest_face"):
        field = faces(mass,matrix,stencil=method=="nearest_face")
        errors = []
        for s in range(2):
            source = mass @ matrix[s]
            err = np.linalg.norm(field[...,s,:]-exact[...,s,:])/np.linalg.norm(exact[...,s,:])
            closure = np.max(abs(divergence(field[...,s,:])-source))/np.max(abs(source))
            assert closure < 1.e-11 and (method != "spectral" or err < 1.e-11)
            errors.append(dict(relative_rms=float(err), relative_divergence_max=float(closure)))
        report[method] = errors
    return report


def reject_invalid():
    for signal in (np.ones(8), (-1.)**np.arange(8)):
        src = np.zeros((8,8,8,2))
        src[...,-1] = signal
        try:
            faces(src,np.eye(2))
        except ValueError:
            continue
        raise AssertionError("Accepted unsupported source")


if __name__ == "__main__":
    assert __debug__
    reject_invalid()
    results = [compare(int(n)) for n in sys.argv[1:]]
    print(json.dumps(results,indent=2,allow_nan=False))
