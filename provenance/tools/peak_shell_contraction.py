"""Peculiar contraction on nested shells in the calibrated gas zooms."""
import json
from pathlib import Path
import sys

import numpy as np
from peak_density_growth import snapshot
from peak_eint_gate import reject_negative_internal_energy
from peak_paired_shells import dx, radii, target, vertex
from peak_radial_velocity import geometry, profile
from peak_seed_force_audit import read


def fit(x, v, w):
    # x in comoving kpc/h, velocities in m/s. Fit all nine derivatives
    # and a free translation. Only the trace measures isotropic contraction.
    w = w / w.sum()
    x = x - (x@w)[:, None]
    v = v - (v@w)[:, None]
    xt = (x*w).T
    gram = x@xt
    assert np.linalg.cond(gram) < 10
    grad = np.linalg.solve(gram, xt.T@v.T).T
    c = -np.trace(grad)/3
    shear = (grad+grad.T)/2 + c*np.eye(3)
    spin = (grad-grad.T)/2
    res = v - grad@x
    power = (v*v).sum(axis=0)@w
    left = (res*res).sum(axis=0)@w
    pred = grad@x
    np.testing.assert_allclose(power, left+(pred*pred).sum(axis=0)@w, atol=1e-20, rtol=1.e-10)
    return dict(contraction=c, shear=np.linalg.norm(shear)/np.sqrt(3),
                rotation=np.linalg.norm(spin)/np.sqrt(3), rms_ms=np.sqrt(power),
                residual_ms=np.sqrt(left), gradient=grad.tolist())


def control():
    p = (np.indices((12,)*3).reshape(3,-1)-5.5)*dx
    w = 1+np.sin(p[0])**2
    g = np.array([[-.9,.4,.3],[-.6,-.3,.7],[.1,.7,-1.2]])
    a = fit(p, g@p+np.array([11.,-13.,3.])[:,None], w)
    np.testing.assert_allclose(a['gradient'],g,atol=1.e-13,rtol=0)
    np.testing.assert_allclose([a['contraction'],a['residual_ms']],[.8,0.],atol=1.e-12,rtol=0)
    # A uniform contraction plus shear and translation cancels in a shell difference.
    b = fit(p*2, g@(2*p)-100., w[::-1])
    assert abs(a['contraction']-b['contraction'])<1.e-13


def analyse(site, mode):
    step,epoch = {'early':(8,target),'late':(160,.011699877790578905),
                  '320':(320,.01387312356273937)}[mode]
    centre = vertex(site)
    data = {}
    for m in 'qnl':
        if m != 'n':
            def initial(field):
                return read(m,root=site,centre=centre,field=field).astype(float)
            data[m+'_ic'] = initial('ic_deltab'),np.stack([initial('ic_velb'+k) for k in 'xyz'])
        root = Path(site,m)
        reject_negative_internal_energy((root/f'rank_{i}.log').read_text()
                                        for i in range(8 if m=='l' else 16))
        index = 1 if m=='l' else {'early':1,'late':2,'320':3}[mode] - int(m=='n' and mode!='early')
        from peak_density_growth import snapshot_number
        index = snapshot_number(site, m, step, index)
        a, d, v = snapshot(m,index,step,root=root,centre=centre,velocity=True)
        np.testing.assert_allclose(a,epoch,rtol=1.e-10,atol=0)
        data[m] = d,v
    assert all(d.shape==(128,)*3 and np.min(d)>-1 and np.isfinite(v).all() for d,v in data.values())
    ref = json.loads(Path('reference.json').read_text())
    shifts = [(0,0,0)] + [tuple(k*r) for k in (-1,1) for r in np.eye(3,dtype=int)]
    results = []
    for order in (8,16):
        for r in radii:
            geom = geometry(r,order)
            inner,_,shell,unit,radius = geom
            take = shell>0
            pos = (unit[:,take]*radius[take])*dx
            w = shell[take]
            refrow, = [row for row in ref['rows'] if row['site']==site and row['order']==order
                       and row['radius_ckpc_h']==r*dx]
            np.testing.assert_array_equal(centre,refrow['centre'])
            for shift in (shifts if r<32 and order==16 else shifts[:1]):
                sl = tuple(slice(64+k-2*r,64+k+2*r) for k in shift)
                fields = {}
                for m,(d,v) in data.items():
                    fields[m] = d[sl], v[(slice(None),*sl)][:,take]*1000
                dd = fields['q'][0]-fields['n'][0]
                dv = fields['q'][1]-fields['n'][1]
                fits = {}
                for m,(d,v) in fields.items():
                    row = dict(volume=fit(pos,v,w),mass=fit(pos,v,w*(1+d[take])),
                               excess=((inner-shell)*d).sum())
                    if shift==shifts[0]:
                        old = profile(*data[m],geom)
                        row['inward_ms'] = old['inward_kms']*1000
                        if mode=='early' or m.endswith('_ic'):
                            for name in ('inward_kms','excess','mean_radius_cells'):
                                np.testing.assert_allclose(old[name],refrow['profiles'][m][name],rtol=1.e-10,atol=1.e-16)
                    fits[m]=row
                pair = fit(pos,dv,w)
                np.testing.assert_allclose(pair['gradient'],
                    np.array(fits['q']['volume']['gradient'])-fits['n']['volume']['gradient'],
                    rtol=1.e-9,atol=1.e-13)
                fits['q_minus_n'] = dict(volume=pair,excess=((inner-shell)*dd).sum(),
                    mass=fit(pos,dv,w*(1+fields['q_ic'][0][take])))
                results.append(dict(order=order,shift=list(map(int,shift)),radius_cells=r,
                                    inner_ckpc_h=r*dx,outer_ckpc_h=2*r*dx,fields=fits))
            del geom, inner, shell, unit, radius, pos
    # Subtract the adjacent outer shell to cancel contraction uniform in space.
    for row in results:
        outer = [b for b in results if b['order']==row['order'] and b['shift']==row['shift']
                 and b['radius_cells']==2*row['radius_cells']]
        if outer:
            for key,f in row['fields'].items():
                for method in ('mass','volume'):
                    f[method]['inner_minus_outer'] = (f[method]['contraction']
                        -outer[0]['fields'][key][method]['contraction'])
    return dict(site=site,step=step,aexp=epoch,centre=centre.tolist(),rows=results)


if __name__=='__main__':
    assert not sys.flags.optimize
    control()
    print(json.dumps(analyse(*sys.argv[1:]),indent=2,allow_nan=False))
