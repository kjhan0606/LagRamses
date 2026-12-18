"""Compare DDO 154 solved QUMOND and a scalar algebraic ring estimate."""
import json
import numpy as np

KPC=3.0856775814913673e19
A0=1.2e-10
cases=json.load(open('ring_fields.json'))
assert len(cases)==8
out={'galaxy':'DDO 154','a0_ms2':A0,
     'definition':'The algebraic estimate applies simple-nu to the median Newtonian inward ring acceleration.',
     'cases':[],'tests':{}}
def calculation(case):
    r=np.asarray(case['radii_kpc'])*KPC
    vb=np.asarray(case['baryon_kms']);q=np.asarray(case['qumond_kms'])
    assert r.shape==vb.shape==q.shape==(12,) and min(vb)>0 and min(q)>0
    g=vb**2*1e6/r
    nu=.5*(1+np.sqrt(1+4*A0/g))
    approx=vb*np.sqrt(nu)
    return dict(radii_kpc=case['radii_kpc'],baryon_kms=vb.tolist(),
       q_kms=q.tolist(),algebraic_kms=approx.tolist(),delta_kms=(q-approx).tolist(),
       relative_acceleration=(q*q/approx**2-1).tolist())
for case in cases:
    result=calculation(case)
    result.update(height_kpc=case['height_kpc'],box_kpc=case['box_kpc'],mesh=case['mesh'])
    result['max_abs_delta_kms']=float(np.max(abs(np.array(result['delta_kms']))))
    result['max_abs_relative_acceleration']=float(np.max(abs(np.array(result['relative_acceleration']))))
    out['cases'].append(result)
for height in (.2,.65):
    def pick(box,mesh):
        x=[c for c in out['cases'] if c['height_kpc']==height and c['box_kpc']==box and c['mesh']==mesh]
        assert len(x)==1
        return x[0]
    a,b,c=pick(64,512),pick(64,1024),pick(128,1024)
    for x in (a,c):np.testing.assert_array_equal(x['radii_kpc'],b['radii_kpc'])
    out['tests'][str(height)]={'same_box_512_to_1024_max_q_kms':float(np.max(abs(np.array(a['q_kms'])-b['q_kms']))),
      'same_box_512_to_1024_max_gap_kms':float(np.max(abs(np.array(a['delta_kms'])-b['delta_kms']))),
      'same_spacing_64_to_128_max_q_kms':float(np.max(abs(np.array(a['q_kms'])-c['q_kms']))),
      'same_spacing_64_to_128_max_gap_kms':float(np.max(abs(np.array(a['delta_kms'])-c['delta_kms'])))}
# Invert the algebraic form and test both asymptotic limits independently.
for g in (1e-20,1e-10,1e-7):
    algebraic=.5*(g+np.sqrt(g*g+4*A0*g))
    np.testing.assert_allclose(algebraic*(algebraic-g),A0*g,rtol=1e-12)
print(json.dumps(out,indent=2,allow_nan=False))
