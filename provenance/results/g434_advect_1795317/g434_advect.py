"""Separate entropy advection from the local change during a single native transport step."""
import csv
from pathlib import Path
import runpy
import sys

import numpy as np

sys.path.insert(0,'.')
# Re-extract the native stencils and check oct conservation and shared fluxes.
ctx=runpy.run_path('g434_cold.py')
assert Path('response.csv').read_bytes()==Path('prior.csv').read_bytes()
old,du,before,pick,energy=[ctx[k] for k in ('old','du','before','pick','energy')]
assert before.size==17664
inc=np.fromfile('passive.bin').reshape(len(old),2,4,8,3)
assert np.isfinite(inc).all()
rho=old[...,0]
K=1.e10*before/rho**(5/3)
target=(pick,0)
assert before[target]>0
rows=[]
for t,dt in enumerate((.085,.0425)):
    for j,method in enumerate(('HLLC2','HLLC1','LLF1','LLF9')):
        new=old+du[:,t,j]
        den=new[...,0]
        dk,dl,uniform=np.moveaxis(inc[:,t,j],-1,0)
        np.testing.assert_allclose(rho+uniform,den,rtol=2e-14,atol=0)
        proxy=(rho*K+dk)/den
        logproxy=(rho*(10+np.log(K))+dl)/den-10
        assert np.all(proxy>0) and np.isfinite(logproxy).all()
        actual=energy(new)
        assert np.all(actual>0)
        compression=(den/rho)**(5/3)
        simple=before*compression
        predicted=simple*(proxy/K)
        logpred=simple*np.exp(logproxy-np.log(K))
        part1=simple/before-1
        part2=(predicted-simple)/before
        part3=(actual-predicted)/before
        np.testing.assert_allclose(part1+part2+part3,actual/before-1,rtol=0,atol=1.e-14)
        delta=(actual-predicted)/predicted
        rows.append(dict(method=method,dt=dt,cells=before.size,compression=part1[target],
                         passive_change=part2[target],excess_over_initial=part3[target],
                         total=(actual/before-1)[target],excess_over_passive=delta[target],
                         excess_over_log_passive=(actual/logpred-1)[target],
                         regional_excess_over_passive=actual.sum()/predicted.sum()-1,
                         abs_excess_p50=np.median(abs(delta)),abs_excess_p99=np.quantile(abs(delta),.99),
                         count_exceeding_1pct=int((abs(delta)>.01).sum())))
with open('transport.csv','x') as f:
    out=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
    out.writeheader()
    out.writerows(rows)
