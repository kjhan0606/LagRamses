"""Check wave sampling of real Group 434 FDM velocities on 256 and 512 grids."""
from contextlib import ExitStack
import json
from pathlib import Path
import sys

import numpy as np
from scipy.fft import fftn, ifftn, irfftn, rfftn, fftfreq

from lcdm_g434_music_replay import open_field, read_plane
from qumond_parent_spectra import BOX, N, lattice

H = .6736
Z = 99
HBAR_OVER_MASS = 19.171  # kpc km/s for 10^-22 eV
PHYSICAL_BOX_KPC = 1000*BOX/H/(1+Z)


def input_modes(path, mask):
    with ExitStack() as stack:
        stream, header, shape = open_field(stack, path)
        if shape != (N,)*3:
            raise ValueError('Wrong parent shape')
        np.testing.assert_allclose(np.frombuffer(header[12:],dtype='<f4'),
            [BOX/H/N,0,0,0,1/(1+Z),.315,.685,67.36,.0493017],rtol=2e-6,atol=0.)
        cube = np.empty(shape)
        for plane in cube:
            plane[:] = read_plane(stream,N*N,path).reshape(N,N)
    return rfftn(cube,workers=2)[mask]/N**3


def cube_at(coeff, indices, n):
    grid = np.zeros((n,n,n//2+1),complex)
    grid[tuple(indices[::-1])] = coeff
    return irfftn(grid,s=(n,)*3,norm='forward',workers=2)


def measure(n, indices, velocity, density):
    # Restrict to the original L8 modes and sample their cell-centred phases
    # on both grids. No different random modes or artificial velocity scaling.
    translation = np.exp(1j*np.pi*indices.sum(axis=0)*(1/n-1/N))
    q = 2*np.pi*indices/n
    sine = np.sin(q)
    denom = -4*np.sum(np.sin(q/2)**2,axis=0)
    dx = PHYSICAL_BOX_KPC/n
    phase_modes = 1j*dx/HBAR_OVER_MASS*np.sum(sine*velocity,axis=0)/denom
    phase = cube_at(phase_modes*translation,indices,n)
    rho = 1+cube_at(density*translation,indices,n)
    if rho.min()<=0 or not np.isfinite(phase).all():
        raise ValueError('Invalid interpolated wave')
    wave = np.sqrt(rho)*np.exp(1j*phase)
    spectrum = fftn(wave,workers=2)
    frequencies = 2*np.pi*fftfreq(n,d=dx)
    # Spectral wave current is the discretization in the uniform FFT solver.
    stats = []
    for axis in range(3):
        spatial = 2-axis  # array order z,y,x
        jump = np.roll(phase,-1,axis=spatial)-phase
        principal = (jump+np.pi)%(2*np.pi)-np.pi
        ref = cube_at(velocity[axis]*translation,indices,n)
        norm = np.mean(ref**2)
        centered = HBAR_OVER_MASS/(2*dx)*(principal+np.roll(principal,1,axis=spatial))
        unwrapped = HBAR_OVER_MASS/(2*dx)*(jump+np.roll(jump,1,axis=spatial))
        dim = [1]*3
        dim[spatial] = n
        derivative = ifftn(1j*frequencies.reshape(dim)*spectrum,workers=2)
        spectral = HBAR_OVER_MASS*np.imag(derivative*wave.conj())/rho
        stats.append(dict(axis='xyz'[axis],maximum_phase_jump=float(np.max(abs(jump))),
                          fraction_over_pi=float(np.mean(abs(jump)>=np.pi)),
                          fraction_over_pi_half=float(np.mean(abs(jump)>=np.pi/2)),
                          wrapped_centered_rms_error=float(np.sqrt(np.mean((centered-ref)**2)/norm)),
                          unwrapped_centered_rms_error=float(np.sqrt(np.mean((unwrapped-ref)**2)/norm)),
                          spectral_velocity_rms_error=float(np.sqrt(np.mean((spectral-ref)**2)/norm)),
                          input_velocity_rms_km_s=float(np.sqrt(norm))))
        del jump,principal,ref,centered,unwrapped,derivative,spectral
    # Directional high-frequency wave power above 80% of the Cartesian
    # Nyquist limit. Density transfers alone do not reveal this wave power.
    power = abs(spectrum)**2
    total = float(power.sum())
    low = abs(fftfreq(n))<.4
    core = float(power[np.ix_(low,low,low)].sum())
    return dict(mesh=n, input_mode_mesh=N, axes=stats, min_density=float(rho.min()),
                mean_density=float(rho.mean()), wave_power_outer_nyquist_fraction=1-core/total)


def main(folder):
    mask, wave, _, _ = lattice(N, BOX)
    indices = np.rint(np.asarray(wave)*BOX/(2*np.pi)).astype(int)
    density = input_modes(folder/'ic_deltac',mask)
    velocity = np.array([input_modes(folder/('ic_velc'+axis),mask) for axis in 'xyz'])
    rows = []
    for n in (N,2*N):
        row = measure(n,indices,velocity,density)
        rows.append(row)
        Path('phase_resolution.json').write_text(json.dumps(rows,indent=2,allow_nan=False)+'\n')
        print(json.dumps(row,allow_nan=False),flush=True)


if __name__ == '__main__':
    main(Path(sys.argv[1]))
