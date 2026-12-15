"""NGC 1744 finite positive quadrupoles on a fixed NFW monopole."""
import json
import sys
from pathlib import Path
from multiprocessing import get_context
import numpy as np
from ngc1744_pattern import run, GRIDS, check_grid, forces, dm_v2, K
from ngc1744_damping import select, save, read
from rar_quadrupole import basis, fit, CAP

cases = 'ABCD'
a = np.arange(64.,257.,2)
variants = ('sphere','one','four','plus45','minus45','turn90')


def matrix(report,factor):
    r = np.linspace(a[0],a[-1],(len(a)-1)*factor+1)*K
    gm = r*dm_v2(r,report['m200_msun'],report['r200_kpc'],report['c200'])
    den = np.diff(np.r_[0.,gm])/np.diff(np.r_[0.,r**3])
    assert min(den)>0 and CAP<1
    np.testing.assert_allclose(np.cumsum(den*np.diff(np.r_[0.,r**3])),gm,rtol=1e-12)
    B = basis(r,den,4)[::1,::factor]
    np.testing.assert_allclose(B.sum(-1),basis(r,den,1)[:,::factor,0],atol=1e-9)
    return B


def construct(root):
    report = json.loads((root/'fields/report.json').read_text())
    with np.load(root/'fields/planes.npz') as z:
        q,g = [forces(z['resolved_'+law],report,a)[1][2] for law in ('qumond','newton')]
    target = q-g
    B = matrix(report,4)
    delta = np.linalg.norm(B-matrix(report,2))/np.linalg.norm(B)
    assert delta<1e-3
    c = fit(B,target)
    coeff = dict(sphere=np.zeros(4,complex),one=np.repeat(fit(B.sum(-1,keepdims=True),target),4),
                 four=c,plus45=-1j*c,minus45=1j*c,turn90=-c)
    result,rows = {},[]
    for name,v in coeff.items():
        assert max(abs(v))<=CAP+1e-10
        result[name] = B@v
        residual = np.linalg.norm(result[name]-target)/np.linalg.norm(target)
        for j,x in enumerate(v):
            rows.append(dict(case=root.name,variant=name,inner=64+48*j,outer=112+48*j,
                             real=x.real,imag=x.imag,contrast=abs(x),relative_residual=residual,
                             basis_difference=delta))
    assert rows[8]['relative_residual']<=rows[4]['relative_residual']+1.e-10
    return result,rows


def worker(job):
    name,c,field,args = job
    checks,rings,_ = run(args,case=c,damping=.5,halo_m2=field)
    return [[dict(variant=name,case=c,damping=.5,**row) for row in table] for table in (checks,rings)]


def main(base,beam,out):
    out.mkdir()
    root = base/'ngc1744_centre_grids_1751504/products/fine'
    check_grid(root,GRIDS[1],check_grid(base/'ngc1744_centres_1751479/products',GRIDS[0]))
    tracer = base/'ngc1744_disc_1751472/measured/r00_t00.npz'
    fields,coeff = {},[]
    for c in cases:
        fields[c],rows = construct(root/c)
        coeff.extend(rows)
        print(c,'force residuals',*[round(v['relative_residual'],5) for v in rows[::4]],flush=True)
    save(out/'coefficients.csv',coeff)
    jobs = [(name,c,fields[c][name],('fine',root,w,tracer,beam,{},18))
            for name in variants for c in cases for w in (0,10,20)]
    with get_context('spawn').Pool(4) as pool:
        results = pool.map(worker,jobs,chunksize=1)
    old = base/'ngc1744_damping_1757954/products'
    for i,file,count in [(0,'checks',2592),(1,'rings',16416)]:
        rows = [v for result in results for v in result[i]]
        assert len(rows)==count
        reference = [v for v in read(old/(file+'.csv')) if float(v['damping'])==.5]
        for name in variants:
            block = [v for v in rows if v['variant']==name]
            for ref,v in zip(reference,block,strict=True):
                if name=='sphere' or v['law']=='q':
                    assert all(str(v[k])==s for k,s in ref.items())
        save(out/(file+'.csv'),rows)
    summary,folds = [],[]
    for name in variants:
        tmp = out.parent/name
        tmp.mkdir()
        select([v for v in rows if v['variant']==name],tmp,choices=[(c,.5) for c in cases])
        for file,table in [('selected',summary),('folds',folds)]:
            entries = read(tmp/(file+'.csv'))
            if name=='sphere':
                assert entries==[v for v in read(old/(file+'.csv')) if float(v['damping'])==.5]
            table.extend(dict(variant=name,**v) for v in entries)
    save(out/'selected.csv',summary)
    save(out/'folds.csv',folds)
    for row in summary:
        print('model',row['variant'],row['case'],row['hw'],row['ht'],
              *[round(float(row[k]),5) for k in ('herr','third','held_third','shape','min10','min25')])


if __name__=='__main__':
    main(*map(Path,sys.argv[1:]))
