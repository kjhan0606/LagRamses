"""Matched sky rays and beam smoothing of inward forces, without velocity data."""
from pathlib import Path
import sys
from itertools import product
import numpy as np
from scipy.ndimage import map_coordinates
from vla_angst_metadata import read_csv,write_csv

root = Path('provenance/results')
angles = read_csv(root/'angst_odd_1764021/angles.csv')
beams = read_csv(root/'vla_angst_light_1763831/beams.csv')
cal = read_csv(root/'angst_hi0_1763900/calibration.csv')
phi = np.deg2rad(np.arange(360))
radii = np.array([40.,72.,104.])
rays = np.stack([np.cos(phi),np.sin(phi)])


def basis(pa):
    t = np.deg2rad(float(pa))
    return np.array([[np.sin(t),np.cos(t)],[np.cos(t),-np.sin(t)]])


def quadrature(beam,order):
    nodes,w = np.polynomial.hermite.hermgauss(order)
    v = np.stack(np.meshgrid(nodes,nodes)).reshape(2,-1)
    widths = np.array([float(beam[k]) for k in ('bmaj_arcsec','bmin_arcsec')])
    offsets = basis(beam['bpa_deg'])@(v*widths[:,None]/(2*np.sqrt(np.log(2))))
    weights = np.outer(w,w).ravel()/np.pi
    np.testing.assert_allclose(weights.sum(),1)
    np.testing.assert_allclose(offsets@weights,0,atol=1e-12)
    if order>1:
        np.testing.assert_allclose((offsets*weights)@offsets.T,
            basis(beam['bpa_deg'])@np.diag(widths**2/(8*np.log(2)))@basis(beam['bpa_deg']).T,
            atol=1e-10)
    return offsets,weights


def sample(xy,axis,dx,layers,w):
    pos = basis(axis['pa_deg'])@xy.reshape(2,-1)
    pos[1] /= float(axis['axis'])
    rad = np.linalg.norm(pos,axis=0)
    uv = (pos+320)/dx-.5
    assert rad.min()>0 and uv.min()>=0 and uv.max()<layers.shape[-1]-1
    # Centred spherical terms cancel under this symmetric beam.
    control = np.log1p(rad).reshape(3,360,-1)@w
    np.testing.assert_allclose(control[:,:180],control[:,180:],atol=1e-11)
    out = []
    for layer in layers:
        vec = np.stack([map_coordinates(a,uv,order=1) for a in layer])
        inward = -(vec*pos).sum(axis=0)/rad
        out.append(inward.reshape(3,360,-1)@w)
    return np.array(out)


def analyse(label,planes,dx):
    name = label.replace(' ','')
    axes = [a for a in beams if a['name']==label and a['weighting']=='natural']
    ref, = [a for a in axes if a['isophote']=='1_25p5' and a['thickness']=='0.2']
    beam, = [a for a in cal if a['name']==name and a['weighting']=='natural']
    unit = basis(ref['pa_deg'])@(rays*np.array([[1.],[float(ref['axis'])]]))
    sky = np.rad2deg(np.arctan2(unit[0],unit[1]))
    center = unit[:,None,:]*radii[None,:,None]
    assert len(axes)==8
    selected = [p for p in angles if p['name']==name and p['ml']=='0.5']
    assert len(selected)==36
    W = []
    for p in selected:
        delta = (sky-float(p['pa'])+180)%360-180
        mask = np.floor(np.round(delta*int(p['bins'])/360+.5,10))==0
        assert mask.any()
        W.append((mask.astype(float)-np.roll(mask,180))/(2*mask.sum()))
    W = np.stack(W)
    for order in (1,7,11):
        off,w = quadrature(beam,order)
        xy = center[:,:,:,None]+off[:,None,None,:]
        for a,ml in product(axes,('0.5','0.7')):
            iso = a['isophote']+'_'+a['thickness']
            layers = planes[f'{iso}_{name}_{ml}_0']
            bar,q = sample(xy,a,dx,layers,w)@W.T
            for p,bend_q,bend_h in zip(selected,np.array([-.5,1.,-.5])@q,
                                       np.array([-.5,1.,-.5])@bar,strict=True):
                if order==1 and iso=='1_25p5_0.2':
                    if dx==4 or ml=='0.5':
                        column = 'base' if dx==8 else ('diff' if ml=='0.5' else 'alt')
                        np.testing.assert_allclose(bend_q-bend_h,float(p[column]),atol=1e-11)
                yield dict(name=name,bins=p['bins'],phase=p['phase'],pa=p['pa'],iso=iso,ml=ml,
                           dx=dx,order=order,q=bend_q,h=bend_h)


assert __debug__
rows = []
for folder,dx in zip(sys.argv[1:],(8,4),strict=True):
    with np.load(Path(folder)/'planes.npz') as bank:
        assert bank['dx']==dx
        for label in ('DDO 99','DDO 190'):
            rows.extend(analyse(label,bank,dx))
assert len(rows)==6912
write_csv(Path('details.csv'),rows)
ranges = []
for p in angles:
    if p['ml']!='0.5':
        continue
    key = {k:p[k] for k in ('name','bins','phase','pa')}
    cases = [a for a in rows if all(a[k]==v for k,v in key.items())]
    values = np.array([[a['q'],a['h']] for a in cases]).reshape(2,3,16,2)
    diff = values[...,0]-values[...,1]
    def gap(x):
        q,h = x[...,0],x[...,1]
        return max(q.min()-h.max(),h.min()-q.max())
    ranges.append(dict(**key,lit=p['lit'],coverage=p['coverage'],projection=p['projection'],
                       point_gap=gap(values[:,0]),beam_gap=gap(values[:,2]),
                       all_gap=gap(values),beam_lo=diff[:,2].min(),beam_hi=diff[:,2].max(),
                       mesh=max(abs(diff[1,2]-diff[0,2])),quad=abs(diff[:,2]-diff[:,1]).max(),
                       smooth=abs(diff[:,2]-diff[:,0]).max()))
write_csv(Path('ranges.csv'),ranges)
