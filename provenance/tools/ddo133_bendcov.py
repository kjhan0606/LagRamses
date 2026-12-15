"""Compare exact and diagonal noise propagation for local m=2 force contrasts."""
from pathlib import Path
import csv
import sys
import numpy as np
from ddo133_quadrupole import A,KPC,modes,basis,fit
from ngc2403_external_halo import G

base,src,out = map(Path,sys.argv[1:])
with (src/'covariance.csv').open() as f:
    data = list(csv.DictReader(f))
with (src/'summary.csv').open() as f:
    summary = list(csv.DictReader(f))
r = A*KPC
sel = np.isin(A,np.arange(110,166,11))
D = -.5*np.diff(np.eye(6),n=2,axis=0)
np.testing.assert_allclose(D@np.stack([np.ones(6),A[sel]],axis=1),0)
rows = []
for view,task in ((0,5),(9,7)):
    with np.load(base/f'ddo133_mass_1753409_{task}/products/planes.npz') as f:
        (g,N),(q,F) = [modes(f[f'extended_robust_fine_{m}_plane']) for m in ('g','q')]
    mass = np.diff(np.r_[0,(q-g)*r*r/G])
    B = basis(r,mass*G/np.diff(np.r_[0,r**3]),4)
    target = F[2]-N[2]
    delta = target[:,sel]-B[:,sel]@fit(B,target)
    for level in (12,13):
        def select(table):
            return [d for d in table if int(d['view'])==view and int(d['level'])==level]
        ref, = select(summary)
        C = np.full((12,12),np.nan+0j)
        for d in select(data):
            C[int(d['i']),int(d['j'])] = complex(float(d['real']),float(d['imag']))
        assert np.isfinite(C).all()
        np.testing.assert_allclose(np.sqrt(C.trace().real)/np.linalg.norm(delta),float(ref['over_residual']))
        if level==12:
            coarse = C
        else:
            np.testing.assert_allclose(8*C,coarse,atol=1e-10)
        for name,T in [('raw',np.eye(6)),('bend',D)]:
            T = T/q[sel]
            for j,component in enumerate(('radial','tangential')):
                block = C[6*j:6*j+6,6*j:6*j+6]
                var = (T@block@T.T.conj()).diagonal().real
                diag = T**2@block.diagonal().real
                power = abs(T@delta[j])**2
                record = dict(view=view,level=level,stat=name,component=component,
                              rms=np.sqrt(var.mean()),diagonal=np.sqrt(diag.mean()),
                              diag_factor=np.sqrt(diag.sum()/var.sum()),
                              residual_rms=np.sqrt(power.mean()),relative=np.sqrt(var.sum()/power.sum()))
                print(view,level,name,component,*[round(x,6) for x in list(record.values())[4:]])
                rows.append(record)
out.mkdir()
with (out/'contrast.csv').open('x') as f:
    w = csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n')
    w.writeheader()
    w.writerows(rows)
