"""Noiseless nearest competitor and finite-noise likelihood for omitted QUMOND maps."""
from pathlib import Path
import sys
import numpy as np
from ngc1744_rates import templates, CASES, RATES, save, margin


def main(base,out):
    out.mkdir()
    results = []
    for rho in (0.,np.exp(-1.)):
        C = rho**np.abs(np.subtract.outer(np.arange(6),np.arange(6)))
        q,h,_ = templates(base,C)
        for i,c in enumerate(CASES):
            keep = np.arange(4)!=i
            labels = np.array(list(CASES))[keep]
            for n in (12,16):
                a = q[keep,:n]
                b = h[keep,:,:,:n].reshape(-1,n)
                y = q[i,:n]
                dq = np.linalg.norm(a-y,axis=1)
                dh = np.linalg.norm(b-y,axis=1)
                k,j,l = np.unravel_index(np.argmin(dh),(3,3,24))
                assert not np.isclose(dq.min(),dh.min())
                row = dict(rho=rho,case=c,features=n,nearest_q=labels[dq.argmin()],q_dist=dq.min(),
                           nearest_h=labels[k],rate=RATES[j],contrast=(.1,.2,.3)[l//8],angle=22.5*(l%8),
                           h_dist=dh.min(),limit='q' if dq.min()<dh.min() else 'h')
                for sigma in (.02,.01,.005,.001,.0001):
                    m = margin(y[None]/sigma,a/sigma,b/sigma)[0]
                    # Difference of nearest log likelihoods and the effective
                    # number of comparable templates within each class.
                    lead = .5*(dh.min()**2-dq.min()**2)/sigma**2
                    nq = np.exp(-.5*(dq*dq-dq.min()**2)/sigma**2).mean()
                    nh = np.exp(-.5*(dh*dh-dh.min()**2)/sigma**2).mean()
                    np.testing.assert_allclose(m,lead+np.log(nq/nh),rtol=1e-10,atol=1e-10)
                    row['log_odds_'+str(sigma)] = m
                assert (m>0)==(row['limit']=='q')
                results.append(row)
    save(out/'limits.csv',results)
    print('Checked',len(results),'omitted-map limits')


if __name__=='__main__':
    main(*map(Path,sys.argv[1:]))
