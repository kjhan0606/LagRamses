"""Minimum relative residual under finite kinetic energy budgets."""
import csv
import numpy as np
from sparc_flex import design,response,table


def bounded(H,y,limit):
    u,s,vt=np.linalg.svd(H,full_matrices=False)
    z=u.T@y
    def fit(lam):
        if lam==0:
            keep=s>1e-11*s[0]
            return vt[keep].T@(z[keep]/s[keep])
        return vt.T@(z*s/(s*s+lam))
    if np.linalg.norm(fit(0))<=limit:
        return fit(0)
    lo,hi=0.,s[0]**2
    while np.linalg.norm(fit(hi))>limit:
        hi*=2
    for _ in range(100):
        mid=.5*(lo+hi)
        if np.linalg.norm(fit(mid))>limit:
            lo=mid
        else:
            hi=mid
    sol=fit(hi)
    np.testing.assert_allclose(np.linalg.norm(sol),limit,rtol=1e-8)
    assert np.linalg.norm(H.T@(H@sol-y)+hi*sol)<1e-8*np.linalg.norm(H)*np.linalg.norm(y)
    return sol


with open('pairs.csv') as f:
    pairs=[x for x in csv.DictReader(f) if x['galaxy']=='UGC07524']
assert len(pairs)==10
rows=[]
for i in (9,10):
    r=np.array([float(pairs[i-1][f'r{j}']) for j in range(1,7)])
    beam=30
    radius=np.sort(np.r_[r,(r[1:]+r[:-1])/2])
    for tracer,scale in [('flat',0.),('exp',.25)]:
        g,op=response(r,beam,scale,6,64,.001)
        gg,op2=response(r,beam,scale,8,96,.0005)
        for width in (.35,.7):
            for knots,spread in [(24,.25),(48,.125),(48,.25)]:
                y,A,U,V,B=design(g,op,r,scale,width,spread,knots)
                z,D,UU,VV,BB=design(gg,op2,r,scale,width,spread,knots)
                weight=np.sqrt(g*np.exp(-scale*g))
                T=np.linalg.qr(np.vstack([weight[:,None]*v for v in (U,V)]),mode='r')
                T/=np.sqrt(2)*np.linalg.norm(weight*B)
                Ti=np.linalg.inv(T)
                for count,idx in [(6,slice(None,None,2)),(11,slice(None))]:
                    for cov,stretch in [('iid',0.),('major',1.),('minor',1/np.cos(np.deg2rad(46.)))]:
                        dist=np.subtract.outer(radius[idx],radius[idx])
                        C=np.eye(count)
                        if stretch:
                            fwhm=beam*4.74/206.264806*stretch
                            C=.05*np.eye(count)+.95*np.exp(-2*np.log(2)*(dist/fwhm)**2)
                        for modes in (1,2):
                            W=np.kron(np.linalg.inv(np.linalg.cholesky(C)),np.eye(modes))
                            H=W@A[idx,:modes].reshape(-1,knots)@Ti
                            rhs=W@y[idx,:modes].ravel()
                            for budget in (1,16,256):
                                beta=bounded(H,rhs,np.sqrt(budget))
                                coeff=Ti@beta
                                res=np.linalg.norm(H@beta-rhs)
                                e=(D@coeff-z)[idx,:modes]
                                absolute=np.linalg.norm(W@e.ravel())
                                ref=np.linalg.norm(W@z[idx,:modes].ravel())
                                assert abs(absolute-res)<.0005
                                energy=(gg*np.exp(-scale*gg))@((UU@coeff)**2+(VV@coeff)**2)/2
                                ratio=energy/((gg*np.exp(-scale*gg))@BB**2)
                                assert ratio<=budget*1.0001
                                rows.append(dict(pair=i,tracer=tracer,width=width,spread=spread,knots=knots,
                                     rings=count,modes=modes,budget=budget,cov=cov,energy=ratio,
                                     absolute=absolute,reference=ref,relative=absolute/ref))
assert len(rows)==864
table('weighted.csv',rows)
with open('bounded.csv') as f:
    old={(int(r['pair']),r['tracer'],float(r['width']),int(r['rings']),int(r['modes']),int(r['budget'])):float(r['refined'])
         for r in csv.DictReader(f) if int(r['beam'])==30 and float(r['spread'])==.25}
for r in rows:
    if r['knots']==24 and r['cov']=='iid':
        np.testing.assert_allclose(r['relative'],old[tuple(r[k] for k in ('pair','tracer','width','rings','modes','budget'))],atol=1e-9)
summary=[]
for cov in ('iid','major','minor'):
    for modes in (1,2):
        for budget in (1,16,256):
            select=[r for r in rows if (r['cov'],r['modes'],r['budget'])==(cov,modes,budget)]
            row=dict(cov=cov,modes=modes,budget=budget)
            for count in (6,11):
                vals=[r['absolute'] for r in select if r['rings']==count]
                assert len(vals)==24
                row['min'+str(count)]=min(vals)
                row['max'+str(count)]=max(vals)
            summary.append(row)
            print(cov,modes,budget,*[round(v,6) for v in list(row.values())[3:]])
table('ranges.csv',summary)
