"""Decompose synchronized temperature variance by level and energy range."""
import csv
import json
import math
from pathlib import Path
import sys
from g480_temp import table


def read(path):
    with open(path) as stream:
        return list(csv.DictReader(stream))


def check(x,y,tol=2e-8):
    assert math.isfinite(x) and math.isfinite(y) and math.isclose(x,y,rel_tol=tol),(x,y)


def decode(log):
    bins = {}
    for line in log.splitlines():
        if not line.strip().startswith('RAR_BINS_V1 '):
            continue
        _,step,z,lev,j,*fields = line.split()
        key = tuple(map(int,(step,z,lev,j)))
        assert key not in bins and key[1] in (1,2) and 8<=key[2]<=12 and -240<=key[3]<=-40
        vals = list(map(float,fields))
        n,m,u,e2,k = vals
        assert all(map(math.isfinite,vals)) and min(n,m,u,e2)>0 and int(n)==n and k>=0
        assert m*e2>=u*u*(1-1e-9)
        lo,hi = bounds(key[3],1.)
        assert lo*(1-1e-8)<=u/m<=hi*(1+1e-8)
        bins[key] = vals
    return bins


def bounds(j,factor):
    return (0. if j==-240 else factor*2**(j/4),
            math.inf if j==-40 else factor*2**((j+1)/4))


def analyze(prior):
    bins = decode(Path('run.log').read_text())
    audit = json.loads(Path('audit.json').read_text())['steps']
    regions = read('region.csv')
    old = read(prior/'region.csv')
    assert len(old)==len(regions)==3*len(audit)
    for a,b in zip(regions,old,strict=True):
        for key in ('region','step'):
            assert a[key]==b[key]
        for key in ('a','leaves','mass','internal','kinetic','energy2','T2_K','std_T2_K'):
            check(float(a[key]),float(b[key]),2e-6)
    assert {k[0] for k in bins}==set(range(len(audit)))
    hist,levels,tails = [],[],[]
    for step,rec in enumerate(audit):
        for lev in range(8,13):
            n = sum(v[0] for k,v in bins.items() if k[0]==step and k[2]==lev)
            assert n==int(rec['leaf_counts'].get(str(lev),0))
        for z,label in enumerate(('outside','marked'),1):
            row = regions[3*step+z-1]
            assert int(row['step'])==step and row['region']==label
            subset = [(l,j,*v) for (s,zone,l,j),v in bins.items() if (s,zone)==(step,z)]
            for i,key in enumerate(('leaves','mass','internal','energy2','kinetic'),2):
                check(math.fsum(v[i] for v in subset),float(row[key]))
            mass,mu,sd = [float(row[k]) for k in ('mass','T2_K','std_T2_K')]
            factor = mu*mass/float(row['internal'])
            base = [step,row['a'],label]
            groups = {}
            for lev,j,n,m,u,e2,kin in subset:
                lo,hi = bounds(j,factor)
                share = (factor**2*e2-2*mu*factor*u+mu**2*m)/(mass*sd**2)
                assert share>=-1e-7
                hist.append([*base,lev,j,lo,hi,n,m/mass,factor*u/m,share,kin/u])
                groups.setdefault(lev,[]).append((m/mass,factor*u/m,share,lo,hi))
            merged = sum(groups.values(),[])
            check(math.fsum(x[2] for x in merged),1.,1e-5)
            for lev,items in groups.items():
                f = sum(x[0] for x in items)
                mean = sum(x[0]*x[1] for x in items)/f
                var = sum(x[2] for x in items)
                between = f*((mean-mu)/sd)**2
                assert var-between>=-1e-6
                levels.append([*base,lev,f,mean,var,var-between,between])
            for ratio in (.5,1.5,2.,4.):
                def select(x,certain):
                    if ratio<1:
                        return x[4 if certain else 3]<=mu*ratio
                    return x[3 if certain else 4]>=mu*ratio
                tails.append([*base,ratio,mu*ratio,*[sum(x[i] for x in merged if select(x,certain))
                             for i in (0,2) for certain in (True,False)]])
    table('bins.csv','step a zone level bin low_K high_K leaves mass_fraction mean_K variance_fraction kinetic_over_internal',hist)
    table('levels.csv','step a zone level mass_fraction mean_K variance_fraction within between',levels)
    table('tails.csv','step a zone ratio cut_K mass_low mass_high variance_low variance_high',tails)


def selftest():
    import tempfile
    synthetic = ['step,a,region,leaves,mass,internal,kinetic,energy2,T2_K,std_T2_K']
    records = []
    scale = 2.**-35
    for z,label in enumerate(('outside','marked'),1):
        synthetic.append(f'0,0.01,{label},2,2,{4*scale},1,{10*scale**2},6,3')
        for lev,j,x in [(8,-140,1),(11,-134,3)]:
            records.append(f'RAR_BINS_V1 0 {z} {lev} {j} 1 1 {scale*x} {scale**2*x*x} 0.5')
    synthetic.append('0,0.01,box,4,4,1,1,1,6,3')
    import os
    cwd = Path.cwd()
    with tempfile.TemporaryDirectory(dir=cwd) as tmp:
        try:
            os.chdir(tmp)
            Path('run.log').write_text('\n'.join(records))
            Path('audit.json').write_text(json.dumps(dict(steps=[dict(leaf_counts={'8':2,'11':2})])))
            Path('region.csv').write_text('\n'.join(synthetic))
            analyze(Path.cwd())
            assert len(read('levels.csv'))==4
            for row in read('levels.csv'):
                check(float(row['between']),.5)
                assert abs(float(row['within']))<1.e-12
            assert len(read('tails.csv'))==8
        finally:
            os.chdir(cwd)


if __name__=='__main__':
    assert __debug__
    if sys.argv[1]=='test':
        selftest()
    else:
        analyze(Path(sys.argv[1]))
