"""Reconstruct the periodic native LCDM base source from the two GRAFIC levels."""
from itertools import product

import numpy as np
from scipy.io import FortranFile


def deposit(pos,mass):
    """Periodic cell-centred CIC in xyz order. Coordinates and masses use unit-box units."""
    if pos.shape!=(len(mass),3) or not np.isfinite(pos).all() or not np.isfinite(mass).all() or min(mass)<=0:
        raise ValueError("Invalid source particles")
    cell = 16*pos-.5
    lower = np.floor(cell).astype(int)
    frac = cell-lower
    grid = np.zeros((16,)*3)
    for bits in product((0,1),repeat=3):
        weight = np.where(bits,frac,1-frac).prod(axis=1)
        np.add.at(grid,tuple(((lower+bits)%16).T),weight*mass*16**3)
    np.testing.assert_allclose(grid.mean(),mass.sum(),rtol=2.e-13,atol=0)
    return grid


def sources(folder):
    om,ob,h0,length = np.float32([.315,.0493017,67.36,25/.6736]).astype(float)
    fb = ob/om
    cold = np.zeros((16,)*3)
    gas_mass = np.zeros(16**3)
    gas_moment = np.zeros((16**3,3))
    for lev in (4,5):
        n = 2**lev
        def read(key):
            with FortranFile(folder/f"ic{lev}"/("ic_"+key),"r") as stream:
                raw = stream.read_record("u1")
                np.testing.assert_array_equal(raw[:12].view("<i4"),[n]*3)
                np.testing.assert_array_equal(raw[12:].view("<f4"),
                    np.float32([length/n,0,0,0,.02,om,.685,h0,ob]))
                return np.stack([stream.read_reals("<f4").reshape(n,n) for _ in range(n)]).T.astype(float)

        idx = np.indices((n,)*3).reshape(3,-1).T
        central = np.all((idx>=3*n//8)&(idx<5*n//8),axis=1)
        idx = idx[central==(lev==5)]
        pos = (idx+.5)/n
        mass = (1+read("deltab")[tuple(idx.T)])*fb/n**3
        if not np.isfinite(mass).all() or min(mass)<=.1*fb/n**3:
            raise ValueError("Unexpected gas density")
        parent = np.ravel_multi_index(tuple((idx//(n//16)).T),(16,)*3)
        np.add.at(gas_mass,parent,mass)
        np.add.at(gas_moment,parent,pos*mass[:,None])
        # init_part stores the normalized displacement in a binary32 slab.
        disp = np.column_stack([read("posc"+axis)[tuple(idx.T)] for axis in "xyz"])
        cold += deposit(pos+(disp/(length*h0/100)).astype("<f4"),np.full(len(pos),(1-fb)/n**3))
    np.testing.assert_allclose(cold.mean(),1-fb,rtol=1.e-13)
    gas = deposit(gas_moment/gas_mass[:,None],gas_mass)
    return gas,cold


def poisson(phi,rho,a):
    """Real-space residual independent of the FFTW Green function and potential gauge."""
    if (phi.shape!=(16,)*3 or rho.shape!=phi.shape or not np.isfinite([phi,rho]).all()
            or not np.isfinite(a) or a<=0 or rho.min()<=0):
        raise ValueError("Invalid base potential or density")
    rhs = 1.5*float(np.float32(.315))*a*(rho-rho.mean())
    lap = 16**2*sum(np.roll(phi,1,j)+np.roll(phi,-1,j)-2*phi for j in range(3))
    norm = np.linalg.norm(rhs)
    if norm<=0:
        raise ValueError("Missing density contrast")
    relative = float(np.linalg.norm(lap-rhs)/norm)
    if not np.isfinite(relative) or relative>1.e-9:
        raise ValueError("Base Poisson residual exceeds tolerance")
    return relative


def audit(folder,rho):
    gas,cold = sources(folder)
    delta = rho-gas-cold
    if not np.isfinite(delta).all() or np.max(abs(delta))>1.e-9:
        raise ValueError("Base source differs from gas and particle deposition")
    return dict(gas_mass=float(gas.mean()),cold_mass=float(cold.mean()),deposited_mass=float(rho.mean()),
                max_abs_density_error=float(np.max(abs(delta))),
                gas_density_rms=float(gas.std()),cold_density_rms=float(cold.std()),
                twice_covariance=float(2*np.mean((gas-gas.mean())*(cold-cold.mean()))))
