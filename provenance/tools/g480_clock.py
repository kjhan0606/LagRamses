"""Independent flat matter plus Lambda clock from the GRAFIC start and code dt."""
import gzip
import json
import math
from pathlib import Path
import re
import struct
import sys
from scipy.integrate import quad
from scipy.optimize import brentq

Myr = 365.25*86400e6


def measure(header,deck,log,report,last,n):
    h = struct.unpack('<4i9fi',header)
    a0,om,ol,h0,ob = h[-6:-1]
    assert h[:4]==(48,256,256,256) and h[-1]==48 and om+ol==1 and 0<ob<om<1
    for k,v in zip(('omega_m','omega_l','h0','omega_b'),(om,ol,h0,ob)):
        x, = re.findall(r'^\s*'+k+r'=([^\s]+)',deck,re.M)
        assert float(x)==v
    hubble = 3.08e24/(1e5*h0)
    def age(a):
        return hubble*2*math.asinh(math.sqrt(ol/om)*a**1.5)/(3*math.sqrt(ol))
    def tau(a):
        return quad(lambda x:1/math.sqrt(x**3*(om+ol*x**3)),a0,a,
                    epsabs=2e-13,epsrel=2e-13)[0]
    def expand(t):
        return brentq(lambda a:tau(a)-t,a0,1.,xtol=1e-16)
    records = re.findall(r'\[RAR_FRW_CLOCK\] level=(\d+) end=\s*(\S+) dt=\s*(\S+) seconds=\s*(\S+) endpoint_seconds=\s*(\S+)',log)
    calls = report['thermal']['calls']
    assert records and len(records)==len(calls)
    epoch = float(records[0][1])-float(records[0][2])
    history = {i:(epoch,a0) for i in range(8,last+1)}
    children = 0
    rows = []
    for (lev,t,dt,seconds,endpoint),call in zip(records,calls,strict=True):
        i = int(lev)
        t,dt,seconds,endpoint = map(float,(t,dt,seconds,endpoint))
        assert 8<=i<=last+1 and i==call['level'] and t==call['time_code']
        if i==last+1:
            if not children:
                history[i] = history[last]
            children += 1
        elif children:
            assert i==last and children==2 and history[i+1]==(t,call['aexp'])
            children = 0
        start,a = history[i]
        b = call['aexp']
        assert abs(t-dt-start)<1e-11 and t>start and a<b<1 and 0<seconds<endpoint
        assert math.isclose(endpoint,dt*b*b*hubble,rel_tol=1e-12)
        p,q = expand(start-epoch),expand(t-epoch)
        exact = age(q)-age(p)
        rows.append(dict(level=i,dt=dt,start=a,end=b,predicted_end=q,
                         relative_a=b/q-1,seconds=seconds,analytic_seconds=exact,
                         relative_clock=seconds/exact-1,endpoint_bias=endpoint/exact-1,
                         relative_at_logged_a=seconds/(age(b)-age(a))-1))
        history[i] = (t,b)
    base = [r for r in rows if r['level']==8]
    assert not children and len(base)==n and len({history[i] for i in range(8,last+1)})==1
    assert all(sum(r['level']==i for r in rows)==n*2**max(0,i-9) for i in range(8,last+1))
    computed = math.fsum(r['seconds'] for r in base)/Myr
    assert math.isclose(computed,report['proper_Myr'],rel_tol=1e-13)
    analytic = (age(expand(math.fsum(r['dt'] for r in base)))-age(a0))/Myr
    assert math.isclose(analytic,math.fsum(r['analytic_seconds'] for r in base)/Myr,rel_tol=1e-11)
    return dict(analytic_Myr=analytic,solver_Myr=computed,relative_total=computed/analytic-1,
                max_interval=max(abs(r['relative_clock']) for r in rows),
                max_scale_factor=max(abs(r['relative_a']) for r in rows),
                endpoint_bias=[r['endpoint_bias'] for r in base],intervals=rows)


if __name__=='__main__':
    ref = Path('provenance/results/lcdm_g434_stellar_start_1752802')
    zoom = ref/'zoom'
    with gzip.open(zoom/'run.log.gz','rt') as f:
        replay = measure((ref/'clock/header.bin').read_bytes(),(zoom/'effective.nml').read_text(),
                         f.read(),json.loads((zoom/'audit.json').read_text()),12,3)
    old = json.loads((ref/'clock/elapsed.json').read_text())['intervals']
    for a,b in zip(replay['intervals'],old,strict=True):
        assert a['level']==b['level'] and a['end']==b['end'] and a['seconds']==b['seconds']
        assert math.isclose(a['relative_at_logged_a'],b['relative'],abs_tol=1e-13)
    output = {'control':replay}
    if len(sys.argv)==2:
        src = Path(sys.argv[1])
        with (src/'ic8/ic_deltab').open('rb') as f:
            header = f.read(56)
        output['target'] = measure(header,(src/'effective.nml').read_text(),(src/'run.log').read_text(),
                                   json.loads((src/'audit.json').read_text()),11,2)
    Path('clock.json').write_text(json.dumps(output,indent=2,allow_nan=False)+'\n')
