"""Propagate finite sampling of the fitted halo to the in-plane quadrupole."""
import csv
import sys
from pathlib import Path
import numpy as np
from ddo133_quadrupole import A,KPC,modes,basis,fit
from ngc2403_external_halo import G

base,prior,out = map(Path,sys.argv[1:])
with prior.open() as f:
    counts = list(csv.DictReader(f))
assert len(counts)==16
rows=[]
r=A*KPC
for view,task in ((0,5),(9,7)):
    with np.load(base/f'ddo133_mass_1753409_{task}/products/planes.npz') as f:
        (g,N),(q,F) = [modes(f[f'extended_robust_fine_{m}_plane']) for m in ('g','q')]
    mass = np.diff(np.r_[0,(q-g)*r*r/G])
    B = basis(r,mass*G/np.diff(np.r_[0,r**3]),4)
    target = F[2]-N[2]
    coeff = fit(B,target)
    for level in (12,13):
        sub = [v for v in counts if int(v['view'])==view and int(v['level'])==level]
        assert [int(v['zone']) for v in sub]==list(range(4))
        np.testing.assert_allclose(abs(coeff),[float(v['contrast']) for v in sub])
        var = np.array([float(v['analytic_rms'])**2 for v in sub])
        for name,sel in [('all',A>0),('outer',np.isin(A,np.arange(110,166,11)))]:
            mat = B[:,sel].reshape(-1,4)
            actual = mat@coeff
            err = target[:,sel].ravel()-actual
            norm = np.linalg.norm
            weights = np.sum(abs(mat)**2,axis=0)
            noise = np.sqrt(weights@var)
            weak = np.argmin(abs(coeff))
            dropped = mat[:,weak]*coeff[weak]
            record = dict(view=view,level=level,region=name,
                          sampling_over_halo=noise/norm(actual),sampling_over_residual=noise/norm(err),
                          sampling_over_total=noise/norm(q[sel]),weak=int(weak),
                          weak_variance_share=weights[weak]*var[weak]/noise**2,
                          weak_over_halo=norm(dropped)/norm(actual),
                          weak_over_residual=norm(dropped)/norm(err),
                          omitted_over_residual=norm(err+dropped)/norm(err))
            print(view,level,name,*[round(v,5) for v in list(record.values())[3:]])
            rows.append(record)
out.mkdir()
with (out/'errors.csv').open('x') as f:
    w=csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n')
    w.writeheader()
    w.writerows(rows)
