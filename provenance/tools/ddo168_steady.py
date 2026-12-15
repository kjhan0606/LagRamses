"""Steady m=2 streaming from an axisymmetric gas tracer, conditional on its map."""
import numpy as np


def tracer_slope(grid,r,I,s,h):
    # d ln Sigma / d ln R with the same supports as pressure.
    parts = []
    for x in np.array_split(grid,20):
        d = r-x[:,None]
        k = np.exp(-.5*(d/h)**2)/np.maximum(r,.015)
        dk = d*k/h**2
        parts.append(x*((dk@I)/np.maximum(k@I,1e-80)-dk.sum(1)/k.sum(1)))
    return np.concatenate(parts)


def design(r,t,R,slope):
    # Independent phases 0 and pi/4, so each radial flow component is affine.
    span = R[-1]-R[0]
    u = (r-R[0])/span
    U = np.column_stack((1-u,u))
    V = .5*((1+slope[:,None])*U+r[:,None]*np.array([-1.,1.])/span)
    s,c = np.sin(t)[:,None],np.cos(t)[:,None]
    basis = [c*U]
    for phase in (0.,np.pi/2):
        arg = (2*t-phase)[:,None]
        term = s*np.sin(arg)*U+c*np.cos(arg)*V
        check = .5*((V+U)*np.cos(t[:,None]-phase)+(V-U)*np.cos(3*t[:,None]-phase))
        np.testing.assert_allclose(term,check,atol=1e-10)
        basis.append(term)
    return np.column_stack(basis),U,V


def fitflow(key,model,R,r,t,A,K,w,y,m,slope):
    basis,U,V = design(r,t,R,slope)
    H = A@((K@(w[:,None]*basis))/np.maximum((K@w)[:,None],1e-60))
    take = np.r_[0:4,8:12]
    D = H[take]
    params,_,rank,sv = np.linalg.lstsq(D,y[take]-m[take],rcond=None)
    assert rank==6 and sv[0]/sv[-1]<1e4
    err = y-m-H@params
    np.testing.assert_allclose(D.T@err[take],0,atol=1e-9)
    flow = params[2:].reshape(2,2).T/np.sin(np.deg2rad(key['inc']))
    keep = (r>=R[0])&(r<=R[-1])
    peak = lambda b: np.linalg.norm(b[keep]@flow,axis=1).max()
    return dict(**key,model=model,condition=sv[0]/sv[-1],end_norm=np.linalg.norm(err[take]),
                c1=err[4],s1=err[5],c3=err[6],s3=err[7],third=np.linalg.norm(err[6:8]),
                joint=np.linalg.norm(err[4:8]),peak_U=peak(U),peak_V=peak(V))


def report(rows,out,write_table):
    assert len(rows)==384
    write_table(out/'flows.csv',rows)
    for inc in (57,63,69):
        for cells in (256,512):
            sub = [d for d in rows if d['inc']==inc and d['cells']==cells]
            assert len(sub)==64
            q,h = sub[::2],sub[1::2]
            assert all(a['model']=='q' and b['model']=='nfw' and
                       all(a[k]==b[k] for k in ('map','h','support','cut','tol')) for a,b in zip(q,h))
            diff = [np.linalg.norm([a[k]-b[k] for k in ('c1','s1','c3','s3')]) for a,b in zip(q,h)]
            print('flow',inc,cells,'closer_q',sum(a['joint']<b['joint'] for a,b in zip(q,h)),
                  f'gap={min(diff):.4f},{max(diff):.4f}',
                  ' '.join(f'{k}={min(a[k] for a in sub):.4f},{max(a[k] for a in sub):.4f}'
                           for k in ('end_norm','joint','third','c1','peak_U','peak_V','condition')))
