"""Separate the common gas pattern from the two model-dependent responses."""
import numpy as np


def split(gas,lcdm,qumond,fit):
    # Work with local differential forces. Both projections use the same
    # Newtonian gas-only vector and the same spatial measure.
    b,l,q = gas,lcdm,qumond
    bb = np.vdot(b,b)
    qq = np.vdot(q,q)
    assert bb>0 and qq>0 and b.shape==l.shape==q.shape
    s = fit['scale']
    al,aq = np.vdot(l,b)/bb,np.vdot(q,b)/bb
    d = l-al*b
    p = q-aq*b
    r = q-s*l
    parallel = (aq-s*al)*b
    np.testing.assert_allclose(r,parallel+p-s*d,rtol=0,atol=1e-13*np.sqrt(qq))
    terms = dict(gas_parallel=np.vdot(parallel,parallel)/qq,
                 qumond_transverse=np.vdot(p,p)/qq,
                 cdm_transverse=s*s*np.vdot(d,d)/qq,
                 cross=-2*s*np.vdot(p,d)/qq)
    np.testing.assert_allclose(sum(terms.values()),fit['residual']**2,atol=1e-13,rtol=1e-11)
    assert abs(np.vdot(p,b))<1e-12*np.sqrt(qq*bb)
    assert abs(np.vdot(d,b))<1e-12*np.linalg.norm(l)*np.sqrt(bb)
    norm=np.linalg.norm(p)*np.linalg.norm(d)
    return dict(lcdm_over_gas_projection=al,qumond_over_gas_projection=aq,
                lcdm_unmatched_by_gas=np.linalg.norm(d)/np.linalg.norm(l),
                qumond_unmatched_by_gas=np.linalg.norm(p)/np.linalg.norm(q),
                transverse_cosine=np.vdot(p,d)/norm if norm>0 else None,
                squared_residual_terms=terms)


def control():
    # Parallel gas and equal patterns in the two non-gas fields cancel.
    b=np.array([1.,0.,0.])
    l=np.array([2.,1.,0.])
    x=split(b,l,3*l,dict(scale=3.,residual=0.))
    np.testing.assert_allclose(x['transverse_cosine'],1.)
    np.testing.assert_allclose(x['squared_residual_terms']['cross'],-.4)
    # Opposite non-gas patterns reinforce for a positive fit coefficient.
    y=split(b,l,np.array([2.,-1.,0.]),dict(scale=.6,residual=.8))
    np.testing.assert_allclose(y['transverse_cosine'],-1.)
    np.testing.assert_allclose(y['squared_residual_terms']['cross'],.24)
