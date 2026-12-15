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
    for beam in (10,30):
        for tracer,scale in [('flat',0.),('exp',.25)]:
            g,op=response(r,beam,scale,6,64,.001)
            gg,op2=response(r,beam,scale,8,96,.0005)
            for width in (.35,.7):
                for spread in (.25,.5):
                    y,A,U,V,B=design(g,op,r,scale,width,spread)
                    z,D,UU,VV,BB=design(gg,op2,r,scale,width,spread)
                    weight=np.sqrt(g*np.exp(-scale*g))
                    # Angular mean sin^2 and cos^2 are both 1/2.
                    T=np.linalg.qr(np.vstack([weight[:,None]*v for v in (U,V)]),mode='r')
                    T/=np.sqrt(2)*np.linalg.norm(weight*B)
                    Ti=np.linalg.inv(T)
                    for count,idx in [(6,slice(None,None,2)),(11,slice(None))]:
                        for modes in (1,2,3):
                            H=A[idx,:modes].reshape(-1,24)@Ti
                            rhs=y[idx,:modes].ravel()
                            previous=np.inf
                            for budget in (1,4,16,64,256):
                                beta=bounded(H,rhs,np.sqrt(budget))
                                coeff=Ti@beta
                                residual=np.linalg.norm(H@beta-rhs)/np.linalg.norm(rhs)
                                assert residual<=previous+1e-9
                                previous=residual
                                e=(D@coeff-z)[idx,:modes]
                                validation=np.linalg.norm(e)/np.linalg.norm(z[idx,:modes])
                                energy=(gg*np.exp(-scale*gg))@((UU@coeff)**2+(VV@coeff)**2)/2
                                ratio=energy/((gg*np.exp(-scale*gg))@BB**2)
                                assert ratio<=budget*1.0001 and abs(validation-residual)<.0005
                                rows.append(dict(pair=i,beam=beam,tracer=tracer,width=width,spread=spread,
                                         rings=count,modes=modes,budget=budget,energy=ratio,
                                         residual=residual,refined=validation,rms=np.mean(e**2)**.5))
assert len(rows)==960
table('bounded.csv',rows)
summary=[]
for beam in (10,30):
    for count in (6,11):
        for modes in (1,2,3):
            for budget in (1,4,16,64,256):
                a=[x['refined'] for x in rows if (x['beam'],x['rings'],x['modes'],x['budget'])==(beam,count,modes,budget)]
                assert len(a)==16
                summary.append(dict(beam=beam,rings=count,modes=modes,budget=budget,low=min(a),high=max(a)))
                if beam==30 and budget in (1,16,256):
                    print(count,modes,budget,round(min(a),6),round(max(a),6))
table('ranges.csv',summary)
