"""Fourier components of the discrete Newtonian acceleration of the parent gas."""
import json
from pathlib import Path

import numpy as np
from scipy.fft import rfftn
from peak_z9_flow import read_mesh, N
from ramses_snapshot_units import M_PER_KPC, physical_units


def gravity(model, epoch):
    root = Path(model)
    info = json.loads((root/"summary.json").read_text())["saved"]
    mesh, _ = read_mesh(model, epoch)
    rho = mesh[...,0].copy()
    del mesh
    a, om = info["aexp"], info["omega_m"]
    u = physical_units(root/"output_00001/data_00001.h5",a,info["boxlen_ini"],info["h0"],om)
    unit = u.box_kpc*M_PER_KPC/u.time_seconds**2*1.e12
    source = (rho-rho.mean())*(1.5*om*a*info["gas_mass_code"]*unit)
    k = np.arange(N)
    lap = -4*N**2*np.sin(np.pi*k/N)**2
    den = lap[:,None,None]+lap[None,:,None]+lap[None,None,:N//2+1]
    den[0,0,0] = 1.
    phi = rfftn(source)/den
    phi[0,0,0] = 0.
    g = -1j*N*np.sin(2*np.pi*k/N)
    g[N//2] = 0.
    return [phi*f for f in (g[:,None,None],g[None,:,None],g[None,None,:N//2+1])]
