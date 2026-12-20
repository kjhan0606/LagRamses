"""Measure differential accelerations at fixed sites in the 100 Mpc/h parent."""
import csv
import json
from pathlib import Path
import sys

import h5py
import numpy as np

from g434_align import filtered, tests
from g434_matched_density import snapshot_density
from g434_resolve import A0, check, uniform
from peak_reference_aperture_evolution import rows, stencil, average
from peak_uniform_force import forces
from ramses_snapshot_units import M_PER_KPC, physical_units
from rar_zoom_source import deposit


def dark(path, meta):
    dm = np.zeros((256,)*3)
    with h5py.File(path) as f:
        p = f['particles']
        assert len(p['mass']) == meta['particles'] == 256**3
        for i in range(0,256**3,262144):
            sl = slice(i,i+262144)
            mass = p['mass'][sl]
            assert (mass>0).all() and (p['ptypep'][sl]==0).all()
            xyz = np.column_stack([p[f'x_{j}'][sl] for j in (1,2,3)])
            deposit(dm, xyz, mass, np.zeros(3,dtype=int), 8)
    check(dm.sum(),meta['cdm_mass'],rtol=1.e-9,atol=0)
    check(dm.sum()+meta['gas_mass'],1.,rtol=1.e-6,atol=0)
    return dm*256**3


def read_fields(points, pilot, reference):
    fields, runs = {}, {}
    for model in 'lqn':
        src = Path(model)
        path = src/'output_00001/data_00001.h5'
        assert path.with_name('info_00001.txt').is_file()
        run = runs[model] = json.loads((src/'summary.json').read_text())
        delta, h = snapshot_density(path)
        assert run['saved']==h and run['leaves']==256**3 and delta.min()>-1
        check(h['aexp'],.02000715729523397,rtol=1.e-10,atol=0)
        check([h['boxlen_ini'],h['omega_m']],[100.,.315 if model=='l' else .0493017],rtol=1.e-6)
        unit = physical_units(path,h['aexp'],h['boxlen_ini'],h['h0'],h['omega_m'])
        cell_m = unit.box_kpc*M_PER_KPC/256
        scale = 1.5*h['omega_m']*h['aexp']*cell_m*256/unit.time_seconds**2
        if model=='l':
            cell = cell_m
        check(cell_m,cell,rtol=1.e-11,atol=0)
        outer = stencil(4)
        contrast = average([delta],points[:6],stencil(2))-average([delta],points[:6],outer[(outer**2).sum(1)>4])
        for r,v in zip(pilot,contrast[:,0],strict=True):
            check(v,float(reference[r['sample_signs']][model]),atol=1.e-14,rtol=1.e-8)
        rho = (1+delta)*h['gas_mass_code']
        if model=='l':
            fields['L'] = -np.array(uniform(rho+dark(path,run),scale,0.)[0])
        if model=='n':
            fields['N'] = -np.array(uniform(rho,scale,0.)[0])
        else:
            gn,gq,en,eq = forces((rho-rho.mean())*scale,A0)
            assert max(en,eq)<1.e-9
            if model=='l':
                old = uniform(rho,scale,A0)
                for a,b in zip((gn,gq), old, strict=True):
                    assert np.linalg.norm(a+b)/np.linalg.norm(a)<1.e-9
                del old
                fields.update(Lb=gn,Lq=gq)
            else:
                fields.update(Q=gq,Qb=gn)
    q,n=runs['q'],runs['n']
    assert q['initial']==n['initial'] and q['stars']==n['stars']==q['sinks']==n['sinks']==0
    for k in ('steps','time_final','gas_mass_code','aexp','min_dt'):
        check(q[k],n[k],rtol=1.e-10,atol=0)
    return fields,cell


def inner(a,b):
    return (a*b).sum(axis=(-1,-2))


def norm(a):
    return np.sqrt(inner(a,a))


def cosine(a,b):
    return inner(a,b)/(norm(a)*norm(b))


def split(g,x):
    # Columns of x are orthogonal with equal norm within each discrete sphere.
    m = (x[:,0]**2).sum()
    slope = x.T@g/m
    trace = np.trace(slope,axis1=-2,axis2=-1)
    iso = trace[:,None,None]*np.eye(3)/3
    tide = .5*(slope+slope.transpose(0,2,1))-iso
    radial = x@iso
    shear = x@tide
    rest = g-radial-shear
    check(inner(g,g),inner(radial,radial)+inner(shear,shear)+inner(rest,rest),
          rtol=1.e-11,atol=0)
    return -trace,radial,shear,rest


def metrics(fields, x, cell):
    g = {k:v-v.mean(axis=1,keepdims=True) for k,v in fields.items()}
    l,lb,lq,q,qb,n = [g[k] for k in ('L','Lb','Lq','Q','Qb','N')]
    out = {}
    for k in ('L','Lq','Q','N'):
        out['rms_'+k] = norm(g[k])/len(x)**.5
        out['compression_'+k] = split(g[k],x)[0]*(31557600.e6)**2/cell
    out['cos_extra'] = cosine(lq-lb,l-lb)
    out['gain_Q_field_only'] = 1-(norm(q-l)/norm(qb-l))**2
    for label,b,a in [('fixed',lq,lb),('evolved',q,n)]:
        out['cos_'+label] = cosine(b,l)
        out['ratio_'+label] = norm(b)/norm(l)
        out['gain_'+label] = 1-(norm(b-l)/norm(a-l))**2
        out['relative_error_'+label] = norm(b-l)/norm(l)
        du = b-l
        _,iso,tide,rest = split(du,x)
        for name,value in [('iso',iso),('tide',tide),('rest',rest)]:
            out[label+'_'+name] = inner(value,value)/inner(du,du)
    return out


def analyze(f,cell,points,pilot,mode,radius):
    x = stencil(radius)
    check(x.T@x,np.eye(3)*(x[:,0]**2).sum())
    check(x.sum(axis=0),0)
    z = np.diag([2.,-2.,0.])
    s = split((x@(z-np.eye(3)))[None],x)
    check(s[0],3)
    check(s[2][0],x@z)
    check(s[3],0,atol=1.e-14)
    samples = []
    for start in range(0,len(points),128):
        idx = tuple(((points[start:start+128,None,:]+x)%256).transpose(2,0,1))
        vectors = {k:v[(slice(None),*idx)].transpose(1,2,0) for k,v in f.items()}
        samples.append(metrics(vectors,x,cell))
    vals = {k:np.concatenate([r[k] for r in samples]) for k in samples[0]}
    assert all(len(v)==8198 and np.isfinite(v).all() for v in vals.values())
    info = dict(mode=mode,radius=radius,cells=len(x),cell_m=cell)
    for label in ('fixed','evolved'):
        check(sum(vals[label+'_'+p] for p in ('iso','tide','rest')),1.,rtol=1.e-11)
    sites = [dict(**info,site=s['sample_signs'],**{k:v[i] for k,v in vals.items()})
             for i,s in enumerate(pilot)]
    compressed = (vals['compression_L'][6:]>0)&(vals['compression_Q'][6:]>0)
    summary = []
    for name,select in [('all',np.ones(8192,bool)),('both_converging',compressed)]:
        assert select.sum()>0
        row = dict(**info,sample=name,count=select.sum())
        for k,v in vals.items():
            a = v[6:][select]
            row[k] = np.median(a)
            if k.startswith(('cos_','gain_')):
                row[k+'_positive'] = (a>0).sum()
        summary.append(row)
    return sites,summary


def main(seed):
    tests()
    pilot = rows('pilot.tsv')
    sample = [r for r in rows('catalog.tsv') if r['sample_signs'].startswith('random_')]
    assert len(pilot)==6 and len(sample)==8192
    points = np.array([[int(r['i'+a]) for a in 'xyz'] for r in pilot+sample])
    with open('reference.csv') as f:
        ref = {r['site']:r for r in csv.DictReader(f) if r['seed']==seed}
    assert ref.keys()=={r['sample_signs'] for r in pilot}
    fields,cell = read_fields(points,pilot,ref)
    sites,stats = [],[]
    for mode in (seed,seed+'_post'):
        if mode!=seed:
            for k in fields:
                fields[k] = filtered(fields[k])
        for radius in (2,4):
            a,b = analyze(fields,cell,points,pilot,mode,radius)
            sites.extend(a)
            stats.extend(b)
    for name,data in [('sites',sites),('stats',stats)]:
        with open(name+'.csv','x') as f:
            w=csv.DictWriter(f,fieldnames=list(data[0]),lineterminator='\n')
            w.writeheader()
            w.writerows(data)


if __name__=='__main__':
    main(sys.argv[1])
