"""Retrospective six-ring SPARC comparison on the 256 kpc FR02 grid."""
import hashlib
import json
from pathlib import Path

import numpy as np

from ngc2403_frozen_bends import PAIR, frozen_bends, design, M_PER_KPC

R = np.array(PAIR['inner_kpc']+PAIR['outer_kpc'])
W = design(R,[PAIR],balance=True)[0]


def observation(v,err, *, radius=R, weights=W):
    R, W = np.asarray(radius,float), np.asarray(weights,float)
    if R.shape != (6,) or W.shape != (6,) or not np.all(np.isfinite([R,W])) or not np.all(R>0):
        raise ValueError("Invalid six-ring design")
    v,err = np.asarray(v,float),np.asarray(err,float)
    if (v.shape!=(6,) or err.shape!=v.shape or not np.isfinite([v,err]).all()
            or not np.all((v>err)&(err>0))):
        raise ValueError("Expected six positive speeds with positive lower endpoints")
    measured = float(W @ (2*np.log10(v)-np.log10(R)))
    signs = np.array([-1.,1.])[:,None]*np.sign(W)
    bounds = measured+2*np.log1p(signs*err/v)@W/np.log(10)
    # Marginal standard deviations are lengths of vectors in a Gram factor.
    lengths = abs(2*W*err/v/np.log(10))
    return dict(radii_kpc=R.tolist(),weights=W.tolist(),v_km_s=v.tolist(),
                errors_km_s=err.tolist(),observed_dex=measured,box_dex=bounds.tolist(),
                linear_diagonal_dex=float(np.linalg.norm(lengths)),
                linear_sigma_range_dex=[float(max(0.,2*lengths.max()-lengths.sum())),
                                        float(lengths.sum())])


def residual(obs,predicted):
    W = np.asarray(obs['weights'],float)
    delta = np.asarray(predicted,float)-obs['observed_dex']
    if not np.isfinite(delta).all():
        raise ValueError("Invalid prediction")
    # Invert the exact signed box endpoints separately for every model.
    a = np.array(obs['errors_km_s'])/np.array(obs['v_km_s'])
    signed = np.sign(delta)[...,None]*np.sign(W)*a
    lo = np.zeros_like(delta)
    falling = np.max(np.where(signed<0,a,0.),axis=-1)
    hi = 1/np.where(delta==0,1.,falling)
    for _ in range(55):
        mid = (lo+hi)/2
        with np.errstate(divide='ignore',invalid='ignore'):
            shift = 2*np.log1p(mid[...,None]*signed)@W/np.log(10)
        enough = (np.any(mid[...,None]*signed<=-1,axis=-1) |
                  (abs(shift)>=abs(delta)))
        hi = np.where(enough,mid,hi)
        lo = np.where(enough,lo,mid)
    if np.any((hi[...,None]*signed)<=-1):
        raise ValueError("Target exceeds positive-speed search domain")
    return dict(model_minus_observed_dex=delta.tolist(),
                minimum_quoted_error_multiplier=np.where(delta==0,0.,hi).tolist(),
                minimum_fractional_speed_bound=np.tanh(abs(delta)*np.log(10)/8).tolist())


def audit(data,root):
    cases = []
    ref = None
    if len(data)!=256:
        raise ValueError("Expected four archived 64-ring curves")
    for ml in (.29,.41,.5,.7):
        rows = data[data['stellar_ml']==ml]
        r = rows['radius_kpc']
        if len(r)!=64 or not np.all(np.diff(r)>0):
            raise ValueError("Unexpected radial sampling")
        if ref is None:
            ref = np.stack([r,rows['vobs'],rows['sigma_vobs']])
            idx = np.searchsorted(r,R)
            np.testing.assert_array_equal(r[idx],R)
            obs = observation(rows['vobs'][idx],rows['sigma_vobs'][idx])
        np.testing.assert_array_equal(ref,np.stack([r,rows['vobs'],rows['sigma_vobs']]))
        scale = 1.e6/(r*M_PER_KPC)
        np.testing.assert_allclose(rows['vbar']**2*scale,rows['gbar_m_s2'],atol=0,rtol=1.e-11)
        grid = dict(spherical_radii_kpc=r,newtonian_midplane_m_s2=rows['gbar_m_s2'],
                    qumond_midplane_m_s2=rows['vqumond']**2*scale)
        model = frozen_bends(root,r,[grid])
        q,n = model['qumond_dex'][0],np.array(model['nfw_dex'][0])
        np.testing.assert_allclose([q,n[4]],[2*W@np.log10(rows[k][idx])
                                             for k in ('vqumond','vnfw')],rtol=0,atol=1.e-12)
        cases.append(dict(stellar_ml=ml,model=model,qumond=residual(obs,q),nfw=residual(obs,n),
                          gap_over_diagonal=((q-n)/obs['linear_diagonal_dex']).tolist()))
    return dict(observation=obs,cases=cases,box_kpc=256,cell_kpc=.125,
                scope="Single pilot bend. Marginal speed errors only. No joint probability.")


if __name__=='__main__':
    root = Path(__file__).resolve().parents[1]/'results'
    archive = root/'ngc2403_external_halo_1324385'
    hashes = {name:digest for digest,name in
              (line.split() for line in (archive/'results.sha256').read_text().splitlines())}
    for name in ('rings.csv','halo.csv'):
        if hashlib.sha256((archive/name).read_bytes()).hexdigest()!=hashes[name]:
            raise ValueError("Changed input table")
    result = audit(np.genfromtxt(archive/'rings.csv',delimiter=',',names=True),root)
    with open('bends.json','x') as f:
        json.dump(result,f,indent=2,allow_nan=False)
