"""Distinguish a mean baryon mass gain from concentration relative to a shell."""
import json
from pathlib import Path
import sys

import h5py
import numpy as np
from peak_density_growth import snapshot
from peak_eint_gate import reject_negative_internal_energy
from peak_mass_weights import weights
from peak_paired_shells import vertex, target, dx
from peak_seed_force_audit import read
from ramses_snapshot_units import physical_units

N = 2**14
AP = np.cbrt(3.e6/(4*np.pi))
EPOCH = {8:target,160:.011699877790578905,320:.01387312356273937}


def convergence(momentum, order):
    """Minus divergence of rho*u in supercomoving box units."""
    out = np.zeros(tuple(n-4 for n in momentum.shape[1:]))
    for axis, u in enumerate(momentum):
        def offset(i):
            window = [slice(2,-2)]*3
            window[axis] = slice(2+i,len(u)-2+i)
            return u[tuple(window)]
        dv = offset(1)-offset(-1)
        if order == 2:
            out -= .5*N*dv
        else:
            assert order==4
            out -= N*(8*dv-offset(2)+offset(-2))/12
    return out


def load(site,step,m,centre):
    num = {8:1,160:2 if m=='q' else 1,320:3 if m=='q' else 2}[step]
    root = Path(site,m)
    reject_negative_internal_energy((root/f'rank_{i}.log').read_text() for i in range(16))
    from peak_density_growth import snapshot_number
    num = snapshot_number(site, m, step, num)
    a,d,v = snapshot(m,num,step,root=root,centre=centre,velocity=True)
    np.testing.assert_allclose(a,EPOCH[step],rtol=1e-11,atol=0)
    path = root/f'output_{num:05d}'/f'data_{num:05d}.h5'
    with h5py.File(path) as f:
        header = f['header'].attrs
        t,box,h0,om,ob,source,mond = [header[k].item() for k in
            ('time','boxlen_ini','h0','omega_m','omega_b','qumond_source_mode','qumond_force_enabled')]
        assert mond==int(m=='q') and source==(127 if site=='q_PP' and m=='q' else 63)
        np.testing.assert_allclose([box,h0,om,ob],[100,67.36,.0493017,.0493017],rtol=1e-7)
        units = physical_units(path,a,box,h0,om)
        cell = units.mass_msun*(ob/om)/N**3
    return [a,t,cell],d,v*(a/(100*box))


def run(site,step):
    centre = vertex(site)
    q,dq,vq = load(site,step,'q',centre)
    n,dn,vn = load(site,step,'n',centre)
    np.testing.assert_allclose(n,q,rtol=1e-12,atol=0)
    a,t,cell = q
    seed = read('q',root=site,centre=centre).astype(float)
    delta = dq-dn
    # Exact symmetric split. A change in velocity at fixed mean density
    # and advection of the density difference by the pair's mean velocity.
    drift = (1+.5*(dq+dn))*(vq-vn)
    adv = .5*(vq+vn)*delta
    flux = (1+dq)*vq-(1+dn)*vn
    np.testing.assert_allclose(flux,drift+adv,rtol=1e-11,atol=1.e-19)
    rate = {'net':convergence(flux,4),'velocity':convergence(drift,4),
            'advection':convergence(adv,4),'second_order':convergence(flux,2)}
    np.testing.assert_allclose(rate['net'],rate['velocity']+rate['advection'],atol=1e-14,rtol=1e-8)
    previous = {8:0,160:8,320:160}[step]
    dt = .0425*(step-previous)
    prior = None
    if previous:
        prior = json.loads(Path("prior.json").read_text())
        assert prior['site']==site and prior['step']==previous and prior['centre']==centre.tolist()
        np.testing.assert_allclose(t-prior['time'],dt,atol=1e-10,rtol=0)
        np.testing.assert_allclose(cell,prior['cell_msun'],rtol=1.e-11,atol=0)
    else:
        ref = json.loads(Path("reference.json").read_text())
        assert ref['site']==site and ref['step']==8
        np.testing.assert_allclose(ref['radius_ckpc_h'],dx*AP,rtol=1e-12)
        for m in 'qn':
            start = Path(site,m,'rank_0.log').read_text().split('RAR_QUMOND_EVOLVE_BEGIN_V1',1)[1].split(None,3)
            assert int(start[0])==0
            np.testing.assert_allclose(t-float(start[1]),dt,atol=1e-10,rtol=0)
    def calc(r,order):
        bound = 64 if r==AP else 2*r
        w,err = weights(r,bound,order)
        assert abs(err)<1.e-3 and w.min()>=0
        sl = (slice(64-bound,64+bound),)*3
        def avg(x):
            return (x[sl]*w).sum()
        mass = cell*4*np.pi*r**3/3
        gain = mass*avg(delta)
        row = dict(r_ckpc_h=r*dx,mean_msun=mass,extra_msun=gain,
                   change_q=mass*avg(dq-seed),change_n=mass*avg(dn-seed))
        np.testing.assert_allclose(row['change_q']-row['change_n'],gain,rtol=1e-10,atol=1.e-9)
        if r==AP:
            if not previous:
                old = ref['fine' if order==16 else 'coarse']
                np.testing.assert_allclose([gain,row['change_q'],row['change_n']],
                    [old['q_minus_newton_msun'],old['change_msun']['q'],old['change_msun']['n']],
                    rtol=1e-11,atol=1.e-6)
            return row
        outer,e = weights(2*r,bound,order)
        ratio = (1+err)/(8*(1+e))
        shell = (outer-ratio*w)/(1-ratio)
        assert shell.min()>-1.e-12
        np.testing.assert_allclose(shell.sum(),1,atol=1e-13,rtol=0)
        # Subtract a shell density scaled to the volume of the inner sphere.
        comp = mass*((w-shell)*delta[sl]).sum()
        row.update(compensated_msun=comp,compensated_over_total=comp/gain)
        # The inner sphere always lies inside the 2-cell stencil margin.
        core = (slice(62-r,62+r),)*3
        wi = w[(slice(r,3*r),)*3]
        np.testing.assert_allclose(wi.sum(),1,atol=1e-13,rtol=0)
        rates = {k:mass*np.sum(u[core]*wi) for k,u in rate.items()}
        row['rates_msun_per_code_time'] = rates
        old = prior['fine' if order==16 else 'coarse'][str(r)] if previous else None
        interval = gain-(old['extra_msun'] if previous else 0.)
        left = old['rates_msun_per_code_time']['net'] if previous else 0.
        trap = .5*dt*(left+rates['net'])
        row.update(interval_msun=interval,endpoint_estimate_msun=trap,
                   endpoint_fractional_residual=(trap-interval)/interval)
        return row
    def report(order):
        return {str(r) if r!=AP else 'aperture':calc(r,order) for r in (4,8,16,32,AP)}
    return dict(site=site,step=step,previous=previous,aexp=a,time=t,dt=dt,centre=centre.tolist(),
                cell_msun=cell,coarse=report(8),fine=report(16))


if __name__=="__main__":
    assert not sys.flags.optimize
    pos = (np.indices((13,)*3,dtype=float)-6)/N
    for k in (2,4):
        np.testing.assert_allclose(convergence(-pos+2.,k),3.,atol=1e-12,rtol=0)
    print(json.dumps(run(sys.argv[1],int(sys.argv[2])),indent=2,allow_nan=False))
