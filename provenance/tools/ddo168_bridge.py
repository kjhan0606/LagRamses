"""Conditional middle-ring prediction from affine intrinsic LOS harmonics."""
import numpy as np


def predict(key,model,R,r,t,A,K,w,y,m):
    # Fit both quadratures at orders one and three jointly. Allow a smooth
    # rotation correction in C1, so this test uses only local curvature.
    modes = np.column_stack((np.cos(t),np.sin(t),np.cos(3*t),np.sin(3*t)))
    u = (r-R[0])/(R[2]-R[0])
    basis = np.column_stack(((1-u[:,None])*modes,u[:,None]*modes))
    beam = (K@(w[:,None]*basis))/np.maximum((K@w)[:,None],1e-60)
    H = A@beam
    train = np.r_[0:4,8:12]
    B = H[train]
    condition = np.linalg.cond(B)
    assert condition < 100
    mapping = np.linalg.solve(B.T,H[4:8].T).T
    np.testing.assert_allclose(mapping@B,H[4:8],atol=1e-11,rtol=0)
    delta = y[train]-m[train]
    prediction = m[4:8]+mapping@delta
    f = (R[1]-R[0])/(R[2]-R[0])
    linear = m[4:8]+(1-f)*delta[:4]+f*delta[4:]
    row = dict(**key,model=model,condition=condition,
               peak_endpoint_coeff=np.max(np.abs(np.linalg.solve(B,delta))))
    for name,v in [('raw',m[4:8]),('linear',linear),('beam',prediction)]:
        err = y[4:8]-v
        for tag,a in zip(('c1','s1','c3','s3'),err):
            row[name+'_'+tag] = a
        row[name+'_third'] = np.linalg.norm(err[2:])
    return row


def summarize(predictions,out,write_table):
    assert len(predictions)==384
    write_table(out/'bridge.csv',predictions)
    comparisons = []
    for q,h in zip(predictions[::2],predictions[1::2]):
        assert (q['model'],h['model'])==('q','nfw')
        key = {k:q[k] for k in ('inc','map','cells','cut','tol','h','support')}
        assert all(h[k]==v for k,v in key.items())
        residual = np.array([[d['beam_'+t] for t in ('c1','s1','c3','s3')] for d in (q,h)])
        assert np.isfinite(residual).all()
        gap = residual[0]-residual[1]
        comparisons.append(dict(**key,gap_c1=abs(gap[0]),gap_third=np.linalg.norm(gap[2:]),
            gap_joint=np.linalg.norm(gap),q_joint=np.linalg.norm(residual[0]),
            halo_joint=np.linalg.norm(residual[1]),closer_q=int(np.linalg.norm(residual[0])<np.linalg.norm(residual[1]))))
    write_table(out/'comparison.csv',comparisons)
    for inc in (57,63,69):
        for cells in (256,512):
            for name,rows,tags in [
                ('pair',comparisons,'gap_c1 gap_third gap_joint q_joint halo_joint'),
                ('q',predictions,'raw_third linear_third beam_third beam_c1 beam_s1 condition peak_endpoint_coeff'),
                ('nfw',predictions,'raw_third linear_third beam_third beam_c1 beam_s1 condition peak_endpoint_coeff')]:
                subset=[d for d in rows if d['inc']==inc and d['cells']==cells and d.get('model','pair')==name]
                assert len(subset)==32
                count = sum(d['closer_q'] if name=='pair' else int(d['beam_third']<d['raw_third']) for d in subset)
                print('middle',inc,cells,name,count,' '.join(
                    f'{k}={min(d[k] for d in subset):.5g},{max(d[k] for d in subset):.5g}' for k in tags.split()))
