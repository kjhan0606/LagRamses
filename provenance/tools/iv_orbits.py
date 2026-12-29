"""First coupled gas and collisionless disc test for the DDO 154 field reversal."""
import json
from pathlib import Path
import re
import sys

import h5py
import numpy as np
from scipy.integrate import cumulative_trapezoid
from scipy.special import ndtri
from scipy.stats import qmc

from ddo154_live_qumond_seed import (UNIT_L, UNIT_T, UNIT_D, UNIT_V, MSUN_G, read_grafic,
    read_live_fields, fast_poisson, fourth_order_force, discrete_phantom_density, stellar_density)
from iv_live import N, DX, A0, MYR, BOX_KPC, X, S, ring_force, measure

NS, NH = 2**17, 2**20
MASS = UNIT_L**3*UNIT_D/MSUN_G
EXT = .003*np.array([1., 1., 0.])/np.sqrt(2.)
SIGN = {'plus':1, 'minus':-1, 'halo':0}


def write(name, data):
    Path(name).write_text(json.dumps(data, indent=2, allow_nan=False)+'\n')


def solve(density, sign):
    def force(rho):
        return fourth_order_force(fast_poisson(rho, DX, 2), DX)
    g = force(density)
    if sign is None:
        return g
    return force(density+discrete_phantom_density(g, DX, A0, sign*A0*EXT))


def quiet(x, v, mass):
    # Place an antipodal partner for every phase-space point.
    phase = np.column_stack([*x, *v])
    assert phase.shape == (len(x[0]), 6)
    table = np.vstack([phase, -phase])
    assert np.max(abs(table[:, :3])) < .5 and np.isfinite(table).all() and mass > 0.
    return np.column_stack([table, np.full(len(table), mass/len(table))])


def prepare():
    seed = json.loads(Path('seed.json').read_text())
    assert N == seed['mesh'] == 128 and BOX_KPC == seed['box_kpc'] == 20.
    gas = read_grafic(Path('ic/ic_d'), N)
    stars = stellar_density(N, seed)
    np.testing.assert_allclose(gas.mean(), seed['input_mass_code'], rtol=1.e-10)
    h = seed['stellar_scale_height_code']
    # Use the same isolated circular speed for both initial stellar populations.
    acc = solve(gas+stars, 0)
    axis = X[N//2:]
    inward = -acc[0, N//2:, 63:65, 63:65].mean((1, 2))
    assert np.all(inward[axis < .30] > 0)
    curve = np.sqrt(np.maximum(0, axis*inward))
    star = np.loadtxt('star_profile_code.dat', skiprows=1)
    grid = np.linspace(0., star[-1,0], 65537)
    cdf = cumulative_trapezoid(grid*np.interp(grid, *star.T), grid, initial=0.)
    a, b, c, d = qmc.Sobol(4, seed=154).random_base2(16).T
    r = np.interp(a*cdf[-1], cdf, grid)
    co, si = np.cos(2*np.pi*b), np.sin(2*np.pi*b)
    z = -h*np.sign(c-.5)*np.log(1.-2*abs(c-.5))
    vc = np.interp(r, np.r_[0.,axis], np.r_[0.,curve])
    # A cold in-plane launch with a local vertical restoring-force estimate.
    vz = h*np.sqrt(np.interp(r, axis, inward/axis).clip(min=0))*ndtri(d)
    disc = quiet([r*co, r*si, z], [-vc*si, vc*co, vz], stars.mean())
    assert len(disc)==NS
    np.savetxt('disc.part', disc, fmt='%.17e')

    # Taper before the periodic boundary. Estimate the isotropic Jeans second
    # moment in the spherical average of the initial Newtonian mass profile.
    radius = np.linspace(0., .48, 65537)
    profile = np.loadtxt('halo_density_code.dat', skiprows=1)
    rho = np.interp(radius, *profile.T)*np.cos(.5*np.pi*np.clip((radius-.40)/.08,0,1))**2
    enclosed = cumulative_trapezoid(4*np.pi*radius**2*rho, radius, initial=0.)
    dist = np.hypot(S[:,:,None],X)
    mbar = np.histogram(dist, bins=radius, weights=(gas+stars)/N**3)[0].cumsum()
    jeans = np.zeros_like(radius)
    jeans[1:] = rho[1:]*(enclosed[1:]+mbar)/radius[1:]**2
    pressure = -cumulative_trapezoid(jeans[::-1],radius[::-1],initial=0.)[::-1]
    sigma = np.sqrt(pressure/rho)
    sample = qmc.Sobol(6, seed=155).random_base2(19)
    r = np.interp(sample[:,0]*enclosed[-1], enclosed, radius)
    theta, mu = 2*np.pi*sample[:,1], 2*sample[:,2]-1
    t = r*np.sqrt(1-mu*mu)
    vel = ndtri(sample[:,3:])*np.interp(r, radius, sigma)[:,None]
    halo = quiet([t*np.cos(theta), t*np.sin(theta), r*mu], vel.T, enclosed[-1])
    assert len(halo)==NH
    np.savetxt('halo.part', halo, fmt='%.17e')
    write('population.json', dict(disc=NS, halo=NH, star_msun=stars.mean()*MASS,
                                  gas_msun=gas.mean()*MASS, truncated_halo_msun=enclosed[-1]*MASS,
                                  max_halo_speed_kms=np.linalg.norm(vel,axis=1).max()*UNIT_V))


def cic(pos, mass):
    x = pos*N-.5
    base = np.floor(x).astype(int)
    delta = x-base
    grid = np.zeros((N,N,N))
    for offset in np.ndindex(2,2,2):
        weights = mass*np.prod(np.where(offset, delta, 1-delta), axis=1)
        np.add.at(grid,tuple(((base+offset)%N).T), weights)
    np.testing.assert_allclose(grid.sum(), mass.sum(),rtol=1.e-12)
    return grid*N**3


def inspect(model, stage):
    sign = SIGN[model]
    log = Path('run.log').read_text()
    assert all(x in log for x in ('Run completed', 'FFTW3 CPU direct Poisson solver enabled',
                                  'FFT direct solve DONE', 'HDF5 output done.'))
    assert not re.search(r'ERROR:|FATAL:|Aborting|failed to converge|\bNaN\b|\bInf\b|eint_min=\s*-|NaN_CHK.*?=\s*[1-9]',log,re.I)
    assert ('full QUMOND with phantom density' in log)==bool(sign)
    if sign:
        field = re.search(r'g_ext = \(([^)]+)\)', log)
        np.testing.assert_allclose(np.fromstring(field[1], sep=' '), sign*EXT*1.2e-8, rtol=3.e-5)
    snap = Path('output_00001/data_00001.h5')
    gas, f, _, t, step = read_live_fields(snap,model)
    init = np.loadtxt('ic/ic_part')
    count = NS+(0 if sign else NH)
    assert init.shape == (count,7)
    with h5py.File(snap) as h:
        p = h['particles']
        assert p.attrs['npart_total'].item()==count and np.all(p['ptypep'][:]==0)
        ids = p['identity'][:].astype(int)-1
        np.testing.assert_array_equal(np.sort(ids),np.arange(count))
        pos = np.column_stack([p[f'x_{i}'][:] for i in (1,2,3)])
        vel = np.column_stack([p[f'v_{i}'][:] for i in (1,2,3)])
        mass = p['mass'][:]
        np.testing.assert_allclose(mass, init[ids,6],rtol=2.e-12,atol=0)
        assert np.all((pos>=0)&(pos<1)) and np.isfinite(vel).all()
    changes = {}
    for name, mask in [('disc',ids<NS),('halo',ids>=NS)]:
        if not mask.any():
            continue
        delta = (pos[mask]-init[ids[mask],:3])%1.-.5
        dv = vel[mask]-init[ids[mask],3:6]
        rms = lambda z: float(np.sqrt(np.mean(np.sum(z*z,axis=1))))
        changes[name] = dict(n=int(mask.sum()), mass_msun=mass[mask].sum()*MASS,
                             rms_shift_pc=1000*BOX_KPC*rms(delta), rms_dv_kms=UNIT_V*rms(dv))
        assert rms(delta)>0 and rms(dv)>0
    gas0 = read_grafic(Path('ic/ic_d'), N)
    error = gas[0].mean()/gas0.mean()-1.
    internal = gas[4]-.5*np.sum(gas[1:4]**2,axis=0)/gas[0]
    assert abs(error)<1.e-8 and gas[0].min()>0 and internal.min()>0
    dt = t*UNIT_T/MYR
    if stage=='first':
        assert step==1 and 0.<dt<.5
        x, m, baryons = init[:,:3]+.5, init[:,6], gas0
    else:
        assert stage=='20myr' and 20.<=dt<20.5 and step>1
        x, m, baryons = pos, mass, gas[0]
    stellar = np.arange(count)<NS if stage=='first' else ids<NS
    source = baryons+cic(x[stellar], m[stellar])
    bar = ring_force(solve(source,None))
    if not sign:
        source += cic(x[~stellar], m[~stellar])
    reference = solve(source, sign if sign else None)
    diff = np.linalg.norm(f-reference)/np.linalg.norm(reference)
    print(model, dt, changes, 'L2',diff,flush=True)
    assert diff < (1.e-7 if stage=='first' else .01)
    measure(gas, bar, ring_force(reference), 'rings.csv')
    write('report.json',dict(model=model, stage=stage, particles=changes, time_myr=dt, step=step,
                             density_min=gas[0].min(), internal_min=internal.min(),
                             mass_error=error, force_relative_L2=diff, bytes=snap.stat().st_size))


if __name__=='__main__':
    if sys.argv[1]=='prepare':
        prepare()
    else:
        inspect(*sys.argv[1:])
