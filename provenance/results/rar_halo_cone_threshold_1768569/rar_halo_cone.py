"""Orientation-independent force-direction bounds for positive ellipsoid mixtures."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq


def condition_bound(q):
    """Sharp eigenvalue-ratio bound, attained inside a prolate (1,q,q) body."""
    if not 0 < q <= 1:
        raise ValueError('Expected a global smallest-to-largest axis ratio in (0,1]')
    e2 = 1 - q*q
    if e2 < 1.e-5:
        n_long = q*q*(1/3 + e2/5 + e2**2/7 + e2**3/9)
    else:
        e = np.sqrt(e2)
        # log((1+e)/q) = atanh(e), with better conditioning as q -> 0.
        n_long = q*q*(np.log((1+e)/q)-e)/e**3
    return (1-n_long)/(2*n_long)


def angle_bound(q):
    kappa = condition_bound(q)
    return np.arcsin(np.clip((kappa-1)/(kappa+1), 0, 1))


def coefficients(axes, lower=0.):
    """Independent direct quadrature of uniform-ellipsoid force coefficients."""
    axis2 = np.square(axes)
    return np.array([quad(lambda t: 1/((a2+t)*np.sqrt(np.prod(axis2+t))),
                          lower, np.inf, epsabs=1.e-11, epsrel=1.e-10)[0] for a2 in axis2])


def angle(u, v):
    return np.arctan2(np.linalg.norm(np.cross(u,v)), np.dot(u,v))


def validate():
    """Verify analytic extremizers and finite exterior evaluations independently."""
    for q in (.1, .2, .4, .6, .8, .95, 1.):
        a = coefficients((1.,q,q))
        kappa = condition_bound(q)
        np.testing.assert_allclose(a[-1]/a[0], kappa, rtol=1.e-9)
        r = np.array([np.sqrt(kappa), 0., 1.])
        r *= q/(2*np.linalg.norm(r))
        np.testing.assert_allclose(angle(r,a*r), angle_bound(q), atol=2.e-10, rtol=1.e-9)
    rng = np.random.default_rng(20261217)
    for _ in range(96):
        q = rng.uniform(.1,1.)
        axes = np.array([1., rng.uniform(q,1.), q])
        r = rng.uniform(.05,3.)*rng.normal(size=3)
        if np.sum((r/axes)**2) <= 1:
            lower = 0.
        else:
            lower = brentq(lambda t: np.sum(r*r/(axes*axes+t))-1, 0, np.dot(r,r))
        a = coefficients(axes, lower)
        assert a[-1]/a[0] <= condition_bound(q)*(1+1.e-9)
        assert angle(r,a*r) <= angle_bound(q)+1.e-10
    # A tangent displacement plus an extreme interior orientation attains
    # the absolute-field angle bound. Antipodal differences have the same
    # inequality, but need not attain the displaced one-point extremum.
    offset = .25
    origin_ray = np.array([1.,0.,0.])
    centre = np.array([offset**2, offset*np.sqrt(1-offset**2),0.])
    relative = origin_ray-centre
    relative /= np.linalg.norm(relative)
    tangent = np.array([relative[1],-relative[0],0.])
    beta = angle_bound(.6)
    force = np.cos(beta)*relative+np.sin(beta)*tangent
    np.testing.assert_allclose(angle(origin_ray,force), beta+np.arcsin(offset), atol=1.e-12)
    return {'prolate_extremizers':7,'triaxial_interior_exterior_cases':96,
            'displaced_absolute_field_extremizers':1}


def selected_predictions(data, radius, height):
    index, = np.flatnonzero(data['s']==radius)
    heights = data['z'].ravel()
    pos = np.flatnonzero(abs(heights)==height)
    assert len(pos)==2 and heights[pos[0]]==height and heights[pos[1]]==-height
    phi = data['phi']
    assert len(phi)==64
    np.testing.assert_allclose(phi[32:]-phi[:32],np.pi,rtol=0,atol=1.e-12)
    excesses=[]
    totals=[]
    for q in ('05','07'):
        field=data['qumond'+q][:,pos,index,:]
        # At the antipode both the radial and restoring bases reverse.
        # Averaging projected components gives (g(x)-g(-x))/2 in
        # the basis at x, with any uniform acceleration removed.
        total=.5*(field[:,0,:]+np.roll(field[:,1,:],32,axis=-1))
        for b in ('05','07'):
            field=data['newtonian'+b][:,pos,index,:]
            baryon=.5*(field[:,0,:]+np.roll(field[:,1,:],32,axis=-1))
            excesses.append(total-baryon)
            totals.append(total)
    return np.concatenate(excesses,axis=1), np.concatenate(totals,axis=1)


def evaluate(data, radius, height):
    excess,total=selected_predictions(data,radius,height)
    x,y=excess
    R=np.sqrt(radius*radius-height*height)
    parallel=(R*x+height*y)/radius
    transverse=(R*y-height*x)/radius
    # Positive parallel and transverse projections at both Newtonian M/L
    # endpoints imply the same signs at intermediate normalizations.
    assert len(x)==256 and min(parallel)>0 and min(transverse)>0
    theta=np.arctan2(transverse,parallel)
    minimum=float(theta.min())
    rows=[]
    thresholds={}
    for shift in (0.,.25,.5,1.):
        delta=np.arcsin(shift/radius)
        thresholds[str(shift)] = (float(brentq(lambda q: angle_bound(q)+delta-minimum,.001,1.))
                                  if delta<minimum else None)
        for q in (.4,.5,.6,.7,.8,1.):
            gamma=angle_bound(q)+delta
            if gamma>=np.pi/2:
                raise ValueError('Cone half-angle is not acute')
            gap=transverse*np.cos(gamma)-parallel*np.sin(gamma)
            # The expression is a linear support-plane violation and hence
            # a lower bound on the Euclidean change in the measured pair.
            coeff_x=(-height*np.cos(gamma)-R*np.sin(gamma))/radius
            coeff_y=(R*np.cos(gamma)-height*np.sin(gamma))/radius
            denominator=abs(coeff_x)*abs(total[0])+abs(coeff_y)*abs(total[1])
            assert min(denominator)>0
            rows.append({'s_kpc':radius,'R_kpc':R,'z_kpc':height,'q0':q,'offset_kpc':shift,
                         'maximum_angle_deg':float(np.degrees(gamma)),
                         'minimum_signed_gap_1e11_m_s2':float(gap.min()),
                         'minimum_separation_1e11_m_s2':float(max(0.,gap.min())),
                         'minimum_fractional_total_force_tolerance':float(max(0.,np.min(gap/denominator)))})
    summary={'s_kpc':radius,'R_kpc':float(R),'z_kpc':height,'antipodal_pair_count':len(x),
             'min_deflection_deg':float(np.degrees(minimum)),
             'max_deflection_deg':float(np.degrees(theta.max())),
             'q_threshold_for_offset':thresholds}
    return summary, rows


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input',type=Path)
    args=parser.parse_args()
    checks=validate()
    summary=[]
    rows=[]
    with np.load(args.input, allow_pickle=False) as data:
        for radius,height in ((3.49,.5),(8.45,.5)):
            case,table=evaluate(data,radius,height)
            summary.append(case)
            rows.extend(table)
    with Path('cone_bounds.csv').open('x') as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]),lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    result={'validation':checks,'observable':'Antipodal force difference divided by two, projected on meridional inward components','examples':summary}
    Path('summary.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print(json.dumps(result,indent=2,allow_nan=False))


if __name__=='__main__':
    main()
