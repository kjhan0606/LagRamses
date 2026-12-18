"""Compare Eulerian velocity response to the endpoint force in paired gas runs."""
import json
from pathlib import Path
import sys
import numpy as np
from peak_cut13_compare import compare, increments, read, test

def diagnose(states):
    out={}
    for size in (48,96):
        i=(96-size)//2
        sl=(slice(None),)+(slice(i,i+size),)*3
        for sep in (1,2,4,8):
            for remove in (False,True):
                v,g=[[increments(pair[j][sl],sep,remove) for pair in states] for j in (0,1)]
                out[f"{size}_{sep}_{'residual' if remove else 'full'}"]=dict(
                    velocity=compare(*v),impulse=compare(*g),
                    response13=compare(v[0],g[0]),response14=compare(v[1],g[1]))
    return out

def check():
    test()
    x=np.indices((96,)*3,dtype=float)
    g=x*x
    sample=diagnose([(.8*g+x,.8*g),(g+x,g)])
    for row in sample.values():
        np.testing.assert_allclose(row['impulse']['relative_l2'],.2)
    r=sample['48_1_residual']
    np.testing.assert_allclose(r['response13']['relative_l2'],0,atol=1e-12)
    np.testing.assert_allclose(r['velocity']['relative_l2'],.2)

def run():
    states=[]
    stamps=[]
    for level in (13,14):
        for b in 'qn':
            path=Path(f'{b}{level}/output_00001/info_00001.txt')
            meta={k.strip():v.strip() for line in path.read_text().splitlines()
                  for k,sep,v in [line.partition('=')] if sep}
            stamps.append([float(meta[k]) for k in ('time','unit_t','unit_l','aexp')])
            assert int(meta['nstep_coarse'])==8 and int(meta['levelmax'])==level
        dv=read('q',level,'velocity')-read('n',level,'velocity')
        dg=read('q',level)-read('n',level)
        states.append((dv,dg*(8*.0425*stamps[-1][1])))
    assert stamps.count(stamps[0])==4
    return dict(aexp=stamps[0][3],dt_code=8*.0425,rms_units='m/s',metrics=diagnose(states))

assert sys.argv[1] in ('pair','test')
check()
print(json.dumps(run() if sys.argv[1]=='pair' else dict(test=True),indent=2,allow_nan=False))
