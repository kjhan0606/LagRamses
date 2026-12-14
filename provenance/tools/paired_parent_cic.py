"""Uniform periodic CIC response of the staged z49 LCDM particle lattice."""
from itertools import product

import numpy as np
from scipy.fft import rfftn
from scipy.io import FortranFile

from lcdm_parent_source import support
from qumond_parent_spectra import BOX


def deposit(displacement):
    """Input xyz displacement in cells on a zyx grid. Return full and first-order contrasts."""
    d = np.asarray(displacement,float)
    n = d.shape[-1]
    if d.shape!=(3,n,n,n) or not np.isfinite(d).all():
        raise ValueError("Invalid particle displacement")
    axes = np.indices((n,n,n))
    # CIC is not differentiable at a cell centre. Differentiate along
    # the supplied displacement by approaching zero from positive amplitude.
    tangent = np.zeros((n,n,n))
    for axis,step in enumerate(d[::-1]):
        tangent += np.roll(np.maximum(step,0),1,axis)+np.roll(np.maximum(-step,0),-1,axis)-abs(step)
    base = np.floor(d[::-1]).astype(int)
    fraction = d[::-1]-base
    density = np.zeros_like(tangent)
    for offset in product((0,1),repeat=3):
        shift = np.array(offset)[:,None,None,None]
        weight = np.prod(np.where(shift,fraction,1-fraction),axis=0)
        np.add.at(density,tuple((axes+base+shift)%n),weight)
    np.testing.assert_allclose([density.mean(),tangent.mean()],[1,0],rtol=0,atol=1.e-13)
    return density-1,tangent


def response(gas,displacement):
    n = len(gas)
    if gas.shape!=(n,n,n) or not np.isfinite(gas).all() or displacement.shape!=(3,n,n,n):
        raise ValueError("Incompatible gas and particle mesh")
    mask,wave,k,weights = support(n,BOX)
    def modes(a):
        return rfftn(a,norm="forward",workers=1)[mask]
    exact,tangent = deposit(displacement*n/BOX)
    linear = sum(-1j*axis*modes(d) for axis,d in zip(wave,displacement,strict=True))
    deposited,first = modes(exact),modes(tangent)
    gas_modes = modes(gas)
    # Proper acceleration projected along i k_hat for the staged z=49 fields.
    factor = 1.5*67.36**2*50**2*1.e6/(.6736*k*3.085677581491367e22)
    cold = factor*(.315-.0493017)
    reference = factor*.0493017*gas_modes+cold*linear
    total = factor*.0493017*gas_modes+cold*deposited
    spatial = cold*(first-linear)
    nonlinear = cold*(deposited-first)
    delta = total-reference
    np.testing.assert_allclose(delta,spatial+nonlinear,rtol=1.e-11,atol=1.e-13*np.max(abs(total)))
    length2 = np.rint((k*BOX/(2*np.pi))**2)
    bands = []
    for lo,hi in ((0,2),(2,4),(4,7),(0,7)):
        w = weights*((length2>lo**2)&(length2<=hi**2))
        def dot(a,b):
            return float(w@(a*b.conj()).real)
        def rms(a):
            return float(np.sqrt(dot(a,a)))
        bands.append(dict(mode_radius_open_closed=[lo,hi],modes=int(w.sum()),
                          linear_total_rms=rms(reference),deposited_total_rms=rms(total),
                          change_rms=rms(delta),directional_minus_linear_rms=rms(spatial),
                          deposited_minus_directional_rms=rms(nonlinear),
                          twice_cross=2*dot(spatial,nonlinear)))
    return dict(bands=bands,max_abs_displacement_cells=float(abs(displacement).max()*n/BOX),
                rms_unit="m/s^2",twice_cross_unit="(m/s^2)^2")


def staged(folder,n):
    def read(key):
        with FortranFile(folder/("ic_"+key),"r",header_dtype="<u4") as f:
            header = f.read_record("u1")
            np.testing.assert_array_equal(header[:12].view("<i4"),[n]*3)
            np.testing.assert_array_equal(header[12:].view("<f4"),
                np.float32([BOX/.6736/n,0,0,0,.02,.315,.685,67.36,.0493017]))
            return np.stack([f.read_reals("<f4").reshape(n,n) for _ in range(n)]).astype(float)
    return response(read("deltab"),np.stack([read("posc"+axis) for axis in "xyz"]))
