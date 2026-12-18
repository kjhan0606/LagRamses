"""Velocity differences versus the final differential force times the elapsed code time."""
import json
from pathlib import Path
import sys
import numpy as np
from peak_common_increment import load_leaves, align, measure, control


def metrics(v,impulse,depth,s):
    rows=measure(v,impulse,depth,s,'endpoint_impulse')
    out={}
    for key,r in rows.items():
        ratio,c=r['ratio'],r['cosine']
        assert abs(c)<=1+1.e-12
        out[key]=dict(pairs=r['pairs'],dv_rms_m_s=r['q_rms'],impulse_rms_m_s=r['reference_rms'],
                      ratio=ratio,cosine=c,slope=c*ratio,
                      residual_over_impulse=np.sqrt(max(0.,(ratio-1)**2+2*ratio*(1-c))))
    return out


def test():
    control()
    u=np.indices((32,32,32),dtype=float)
    for s in [1,4,16]:
        for r in metrics(12-0.75*u,u,np.full(u.shape[1:],7),s).values():
            np.testing.assert_allclose([r['slope'],r['cosine'],r['residual_over_impulse']],[-.75,-1,1.75])
    return dict(test=True)


def run():
    dt=.0425*8
    units=[]
    for branch in ('q','n'):
        text=Path(branch,'output_00001/info_00001.txt').read_text()
        meta={l.split('=')[0].strip():l.split('=')[1].strip() for l in text.splitlines() if '=' in l}
        assert int(meta['nstep_coarse'])==8
        units.append([float(meta[k]) for k in ('time','aexp','unit_l','unit_t')])
    np.testing.assert_array_equal(*units)
    vel=units[0][2]/units[0][3]/100
    def difference(field):
        arrays=[]
        for branch in ('q','n'):
            f,m,x,a=load_leaves('q',Path(branch,'output_00001/data_00001.h5'),field)
            arrays.append((f,m,x))
        q,n,d=align(*arrays)
        q-=n
        q*=vel
        return q,d
    v,d=difference('velocity')
    g,e=difference('gravity')
    np.testing.assert_array_equal(d,e)
    g*=dt
    return dict(aexp=units[0][1],dt_code=dt,velocity_unit_m_s=vel,cells=int((d>=6).sum()),
                increments={s:metrics(v,g,d,s) for s in [1,4,16]})


assert sys.argv[1] in ('test','newton')
result=test()
if sys.argv[1]=='newton':
    result=run()
print(json.dumps(result,indent=2,allow_nan=False))
