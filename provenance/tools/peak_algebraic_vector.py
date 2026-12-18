"""Compare the native QUMOND vector field with a local algebraic estimate."""
import json
from pathlib import Path
import h5py
import numpy as np
from peak_common_increment import align
from peak_zoom_curl import load_leaves
from ramses_snapshot_units import physical_units,M_PER_KPC

A0=1.2e-10

def moment(q,n):
    mag=np.linalg.norm(n,axis=0)
    assert np.isfinite(q).all() and np.isfinite(n).all() and (mag>0).all()
    nu=.5*(1+np.sqrt(1+4*A0/mag))
    alg=n*nu
    sums=[(q*q).sum(dtype=np.longdouble),(n*n).sum(dtype=np.longdouble),
          (alg*alg).sum(dtype=np.longdouble),(q*n).sum(dtype=np.longdouble),
          (q*alg).sum(dtype=np.longdouble),((q-alg)**2).sum(dtype=np.longdouble),len(mag)]
    return np.concatenate((np.asarray(sums,dtype=np.longdouble),
        q.sum(axis=1,dtype=np.longdouble),n.sum(axis=1,dtype=np.longdouble),alg.sum(axis=1,dtype=np.longdouble)))

# Synthetic vector control checks the exact nonlinear estimate, normalization
# and the distinction between a fixed scalar and a position-dependent factor.
n=np.array([[1e-11,1e-10,1e-9],[0.,0.,0.],[0.,0.,0.]])
nu=.5*(1+np.sqrt(1+4*A0/np.linalg.norm(n,axis=0)))
c=moment(n*nu,n)
assert c[5]<1e-45 and c[6]==3
assert c[2]*c[1]-c[3]**2>0

loaded=[];info={}
for label in ('q','n'):
    path=Path(label,'output_00001/data_00001.h5')
    f,mask,origin,a=load_leaves('q',path)
    with h5py.File(path) as h:
        def attr(key):return np.asarray(h['header'].attrs[key]).item()
        units=physical_units(path,a,attr('boxlen_ini'),attr('h0'),attr('omega_m'))
    f*=units.box_kpc*M_PER_KPC/units.time_seconds**2
    loaded.append((f,mask,origin))
    info[label]={'aexp':a,'unit_source':units.source}
np.testing.assert_allclose(info['q']['aexp'],info['n']['aexp'],rtol=0,atol=1e-13)
q,n,depth=align(*loaded)
results={}
for cut in (1,3,6):
    total=np.zeros(16,dtype=np.longdouble)
    # Work in thin slabs to keep peak memory independent of the full sample size.
    for start in range(0,depth.shape[0],8):
        use=depth[start:start+8]>=cut
        if not use.any():continue
        u=q[:,start:start+8][:,use]; v=n[:,start:start+8][:,use]
        total+=moment(u,v)
    qq,nn,aa,qn,qa,err,count=total[:7]
    sq,sn,sa=total[7:10],total[10:13],total[13:16]
    assert count>0 and min(qq,nn,aa)>0
    qqc=qq-sq@sq/count
    nnc=nn-sn@sn/count
    aac=aa-sa@sa/count
    qnc=qn-sq@sn/count
    qac=qa-sq@sa/count
    errc=err-(sq-sa)@(sq-sa)/count
    assert min(qqc,nnc,aac)>0 and errc>=0
    # Independently recompute centred norms directly, avoiding subtractive
    # cancellation in the moment identities.
    direct=np.zeros(5,dtype=np.longdouble)
    for start in range(0,depth.shape[0],8):
        use=depth[start:start+8]>=cut
        if not use.any():continue
        u=q[:,start:start+8][:,use]; v=n[:,start:start+8][:,use]
        nu=.5*(1+np.sqrt(1+4*A0/np.linalg.norm(v,axis=0)))
        a=v*nu
        uc=u-(sq/count).astype(float)[:,None]
        vc=v-(sn/count).astype(float)[:,None]
        ac=a-(sa/count).astype(float)[:,None]
        direct+=np.array([(uc*uc).sum(dtype=np.longdouble),(vc*vc).sum(dtype=np.longdouble),
            (ac*ac).sum(dtype=np.longdouble),(uc*ac).sum(dtype=np.longdouble),
            ((uc-ac)**2).sum(dtype=np.longdouble)],dtype=np.longdouble)
    np.testing.assert_allclose(direct,[qqc,nnc,aac,qac,errc],rtol=1e-8,atol=0)
    results[str(cut)]={'cells':int(count),'q_rms_ms2':float(np.sqrt(qq/count)),
      'newton_rms_ms2':float(np.sqrt(nn/count)),'algebraic_rms_ms2':float(np.sqrt(aa/count)),
      'q_over_newton_rms':float(np.sqrt(qq/nn)),
      'q_algebraic_cosine':float(qa/np.sqrt(qq*aa)),
      'algebraic_relative_l2_error':float(np.sqrt(err/qq)),
      'best_constant_multiplier':float(qn/nn),
      'best_constant_relative_l2_error':float(np.sqrt(max(0.,qq-qn*qn/nn)/qq)),
      'mean_subtracted_q_rms_ms2':float(np.sqrt(qqc/count)),
      'mean_subtracted_newton_rms_ms2':float(np.sqrt(nnc/count)),
      'mean_subtracted_q_algebraic_cosine':float(qac/np.sqrt(qqc*aac)),
      'mean_subtracted_algebraic_relative_l2_error':float(np.sqrt(errc/qqc)),
      'mean_subtracted_best_constant_multiplier':float(qnc/nnc),
      'mean_subtracted_best_constant_relative_l2_error':float(np.sqrt(max(0.,qqc-qnc*qnc/nnc)/qqc))}
print(json.dumps({'scale_factor':info['q']['aexp'],'a0_ms2':A0,'cuts':results,
  'scope':'Native QUMOND and Newtonian fields evolved separately from matching initial gas. Local algebraic estimate is a diagnostic, not a QUMOND solver.'},indent=2,allow_nan=False))
