"""Refit the offset and slope on each radial subset using generalized least squares."""
import numpy as np
import csv

def load(name):
    return np.genfromtxt(name+'.csv',delimiter=',',names=True)
curves,dist=load('curves'),load('distances')
rows=[]
for mesh in (2048,4096):
    for ml in (.5,.7):
        full=curves[(curves['ml']==ml)&(curves['mesh']==mesh)]
        assert len(full)==64
        for cut in (0,2,4):
            t=full[full['r_kpc']>=cut]
            r=t['r_kpc']
            assert np.all(np.diff(r)>0)
            d=2*np.log10(t['q']/t['algebraic'])
            sigma=2*t['sigma']/(np.log(10)*t['observed'])
            X=np.column_stack([np.ones_like(r),np.log10(r)])
            for ell in (0,.5,2):
                R=np.eye(len(r))
                if ell:
                    R=.5*(R+np.exp(-abs(r[:,None]-r[None,:])/ell))
                C=sigma[:,None]*R*sigma[None,:]
                L=np.linalg.cholesky(C)
                def residual(y):
                    wx=np.linalg.solve(L,X)
                    z=np.linalg.solve(L,y)
                    f=np.linalg.lstsq(wx,z,rcond=None)[0]
                    e=z-wx@f
                    np.testing.assert_allclose(wx.T@e,0,atol=1e-7)
                    return np.linalg.norm(e)
                D=residual(d)
                np.testing.assert_allclose(residual(d+X@[1.2,-.8]),D,atol=1e-10)
                q=residual(2*np.log10(t['q']/t['observed']))**2
                a=residual(2*np.log10(t['algebraic']/t['observed']))**2
                if cut==0:
                    z=dist[(dist['mesh']==mesh)&(dist['ml']==ml)&(dist['width']==0)&(dist['corr']==ell)]
                    assert len(z)==9
                    for k,v in [('q_alg',D),('chi2_q',q),('chi2_alg',a)]:
                        np.testing.assert_allclose(z[k],v,rtol=1e-9)
                rows.append(dict(mesh=mesh,ml=ml,cut=cut,ell=ell,rings=len(r),
                                 max_kms=max(abs(t['q_minus_alg'])),D=D,q=q,alg=a))
            s=rows[-3:]
            print(mesh,ml,cut,len(r),s[0]['max_kms'],min(z['D'] for z in s),max(z['D'] for z in s),s[0]['q'],s[0]['alg'])
with open('cuts.csv','x') as f:
    w=csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n')
    w.writeheader()
    w.writerows(rows)
