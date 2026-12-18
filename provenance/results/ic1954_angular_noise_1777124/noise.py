"""Sensitivity of the frozen IC 1954 force scores to hypothetical LOS errors."""
import csv
import json
import sys
from pathlib import Path
import numpy as np

weights=json.loads(Path('weights.json').read_text())['weights']
photo,=json.loads(Path('light.json').read_text())
beam=np.array(photo['hi']['restoring_beam_arcsec'])
assert photo['galaxy']=='IC1954' and (beam>0).all()
angles=np.arange(-4,5)*np.pi/32
def axes(pa):
    s,c=np.sin(np.deg2rad(pa)),np.cos(np.deg2rad(pa))
    return np.array([[s,c],[c,-s]])

def load(file):
    with open(file) as f:
        return list(csv.DictReader(f,delimiter='\t'))

full=sys.argv[1]=='full'
if full:
    gaps={row['weights']:float(row['margin']) for row in load('scores.tsv')
          if row['CO']=='range' and row['grid']=='all'}
else:
    gaps={row['radii']+'_'+row['remove']:float(row['train_lower']) for row in load('margins.tsv')
          if row['scope']=='molecular'}
assert gaps.keys() <= weights.keys()
assert all(key in gaps or not np.any(w) for key,w in weights.items())
out=[]
for label,grid in weights.items():
    w=np.asarray(grid)
    if not w.any():
        assert label.endswith('_square') and gaps.get(label,0)==0
        continue
    r=np.linspace(40,104,len(w))[:,None]
    # g in units of 10^-12 m/s^2 per (km/s)^2.
    k=1.e18/(r*np.deg2rad(1/3600)*12800*3.0856775814913673e19)
    gap=gaps[label]
    for name,g in photo['geometries'].items():
        q=g['q']
        p=np.sqrt(1-q*q)*np.cos(angles)
        pos=np.stack([r*np.cos(angles),q*r*np.sin(angles)],axis=-1).reshape(-1,2)
        sky=np.vstack([pos,-pos])@axes(g['pa_deg'])
        xy=(sky@axes(photo['hi']['restoring_beam_pa_deg']))/beam
        dist2=((xy[:,None,:]-xy[None,:,:])**2).sum(2)
        c=np.exp(-2*np.log(2)*dist2)
        np.linalg.cholesky(c)
        # The estimator averages the squared deprojected speeds on both sides.
        # A known noise variance can be subtracted before the angular projection.
        b=np.tile((w*k/(2*p**2)).ravel(),2)
        for speed in (80.,120.,160.):
            u=np.broadcast_to(speed*p,w.shape).ravel()
            y=np.r_[u,-u]
            assert abs(b@(y*y))<1.e-7
            a=2*b*y
            # Illustrative m=3 LOS perturbation with one phase across all radii.
            def odd(f):
                h=np.broadcast_to(f,w.shape).ravel()
                return np.r_[h,-h]
            basis=np.column_stack([odd(np.cos(3*angles)),odd(np.sin(3*angles))])
            response=a@basis
            if label.endswith('_linear'):
                np.testing.assert_allclose(response,0,atol=1e-9)
                h=basis[:,0]
            else:
                h=basis@(response/np.linalg.norm(response))
            bias=(b@((y+h)**2-y*y))
            np.testing.assert_allclose(bias,np.linalg.norm(response)+b@(h*h),rtol=1e-9,atol=1e-10)
            for model,C in [('independent',np.eye(len(y))),('beam_overlap',c)]:
                # Exact variance with zero-mean Gaussian additive velocity errors.
                linear=a@C@a
                quadratic=2*b@(C*C)@b
                assert min(linear,quadratic)>0
                sigma1=np.sqrt(linear+quadratic)
                target=max(0.,gap)/3
                s=np.sqrt(2*target**2/(linear+np.sqrt(linear**2+4*quadratic*target**2)))
                np.testing.assert_allclose(np.hypot(s*np.sqrt(linear),s*s*np.sqrt(quadratic)),target,atol=1.e-13)
                out.append(dict(weights=label,geometry=name,circular_kms=speed,covariance=model,
                    signed_gap=gap,score_sd_at_1kms=sigma1,signed_gap_over_sd=gap/sigma1,
                    max_error_kms_for_gap_3sd=s,third_harmonic_bias_at_1kms=bias,
                    third_harmonic_linear_response=np.linalg.norm(response)))
with open('sensitivity.tsv','x') as f:
    wr=csv.DictWriter(f,fieldnames=list(out[0]),delimiter='\t',lineterminator='\n')
    wr.writeheader()
    wr.writerows(out)
summary={}
for name in weights:
    select=[v for v in out if v['weights']==name and v['circular_kms']==120.]
    if not select and not np.any(weights[name]):
        continue
    assert len(select)==4
    summary[name]={k:[min(v[k] for v in select),max(v[k] for v in select)] for k in list(out[0])[4:]}
print(json.dumps(summary,allow_nan=False,indent=2))
