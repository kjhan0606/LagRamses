"""Compare numerical values directly with all eight tables of Paper I.
The archived fields, photometric inputs and prior halo bounds are the inputs.
"""
import re
import json
import csv
from pathlib import Path
import numpy as np

ROOT=Path(__file__).resolve().parent
R=ROOT/"provenance/results"
tex=(ROOT/"paper1.tex").read_text()
result={}


def read(p):
    with p.open() as f:
        return list(csv.DictReader(f))


def check(key, rows, skip=0):
    section=tex.split(r'\label{tab:'+key+'}')[1].split(r'\bottomrule')[0].split(r'\midrule')[-1]
    actual=[]
    for row in section.split(r'\\'):
        if '&' not in row: continue
        cells=[]
        for item in row.strip().split('&')[skip:]:
            cell=item.strip().replace('$','').replace(r'\geq','').replace(r'\leq','').strip()
            cells.append(cell)
        actual.append(cells)
    if actual!=rows:
        print(key,"actual",actual,"expected",rows,flush=True)
        raise AssertionError(key)
    result[key]=rows
    print(key,len(rows),"rows checked",flush=True)


def fixed(x,n=3):
    return f'{x:.{n}f}'


def up(x):
    return fixed(np.ceil(1000*x)/1000)


def down(x):
    return fixed(np.floor(1000*x)/1000)


def contrasts():
    rows=[]
    groups=json.loads((R/'rar_ring_projection_1759026/rings.json').read_text())
    for name,idx in [('ngc7793_bend_data_1749720',0),('ddo154_force_grid_1749719',1)]:
        w=np.array(groups[idx]['rows'])
        z=[x for x in read(R/name/'same_halo.csv') if float(x['tolerance_dex'])==.05]
        row=[str(w.shape[1]-1),str(np.linalg.matrix_rank(w,tol=1.e-10))]
        for kind in ('diagonal','exponential_1kpc'):
            u=max(float(x['upper_bend_share']) for x in z if x['covariance']==kind)
            row.append(fixed(100*u,2))
        rows.append(row)
    check('shares',rows,1)
    d=json.loads(Path('summary.json').read_text())
    m=json.loads(Path('report.json').read_text())['fine']
    rows=[]
    bg=[]
    for tr in ('sparc','cb1989','circular'):
        for kind in ('diagonal','exponential_1kpc'):
            values=d[tr+'_'+kind]
            a,b=values['bends'],values['residual']
            row=[down(a['lower'])+' to '+up(a['upper']),up(b['upper'])]
            rows.append(row)
        bg.append([down(m[tr]['outermost_bound']),up(m[tr]['quad_upper'])])
    check('distances',rows,3)
    check('marginal',bg,2)
    rows=[]
    for r in read(Path("mass/summary.csv"))[:6]:
        row=[fixed(float(r['flux']),2 if r['photometry']=='Dale_table2' else 3),
             fixed(float(r['ml']),2)]
        for k in ('q_inflation','q_unscaled','nom_inflation','nom_unscaled'):
            lo,hi=[fixed(float(r[k+f]),2) for f in ('_lo','_hi')]
            row.append(lo if lo==hi else lo+'--'+hi)
        rows.append(row)
    check('ddo52-mass',rows)


def spiral():
    data=R/'ngc2403_external_halo_1324385'
    rows=read(data/'rings.csv')
    haloes=read(data/'halo.csv')
    tab,grid=[],[]
    for ml in (.5,.7):
        z=[a for a in rows if float(a['stellar_ml'])==ml]
        r,b,q,v,n=(np.array([float(a[k]) for a in z]) for k in
                  ('radius_kpc','vbar','vqumond','vobs','vnfw'))
        assert len(r)==64 and (r>=10).sum()==22
        def pair(speed):
            def compute(radii):
                j=np.flatnonzero(np.isin(r,radii))
                np.testing.assert_array_equal(r[j],radii)
                x=np.log(r[j])
                y=np.log10(speed[j]**2/r[j])
                w=np.diff(x)
                return y[1]-(w[1]*y[0]+w[0]*y[2])/w.sum(),w.prod()
            a,p=compute([1.06,1.47,1.87])
            h,k=compute([1.97,2.37,2.78])
            return 2*(p*h-k*a)/(p+k)
        def outer(speed):
            return fixed((speed-v)[r>=10].mean(),2)
        assert fixed(pair(v),5)=='0.00283'
        tab.append([fixed(ml,2),fixed(pair(q),5),fixed(pair(n),5),outer(q),outer(n)])
        if ml!=.7:continue
        for ds in (-.15,0,.15):
            row,delta,res=[],[],[]
            for dc in (-.11,0):
                a,=[a for a in haloes if float(a['distance_mpc'])==3.16 and
                    float(a['stellar_offset_dex'])==ds and float(a['c_offset_dex'])==dc]
                m,c,rv=[float(a[k]) for k in ('dmo_m200c_msun','concentration','r200c_kpc')]
                def f(t):
                    return np.log1p(t)-t/(1+t)
                speed=np.sqrt(b*b+4.30091727003628e-6*(1-.046/.272)*m*f(c*r/rv)/(f(c)*r))
                if dc==ds==0:np.testing.assert_allclose(speed,n,rtol=1.e-12)
                delta.append(f'{1000*(pair(speed)-pair(q)):+.3f}')
                res.append(outer(speed))
            grid.append([fixed(m/1.e11)]+delta+res)
    check('ngc2403',tab)
    check('crossing',grid)


def dwarf():
    data=json.loads((R/'ddo154_force_grid_1749741/profile.json').read_text())
    ids=np.array(data['scored_indices'])
    r=np.array(data['field_radii_kpc'])[ids]
    w=np.array(data['weights'])
    groups=json.loads(Path('rings.json').read_text())
    obs=data['observations']
    values={}
    for case in data['settings']:
        if case['height_kpc']!=.65:continue
        h=(case['box_kpc'],case['mesh'])
        b=np.array(case['baryon_kms'])[ids]
        q=np.array(case['qumond_kms'])[ids]
        g,=[x for x in groups if x['tracer']=='circular' and x['setting']=={k:case[k] for k in ('height_kpc','box_kpc','mesh')}]
        np.testing.assert_allclose(r,g['r_kpc'])
        models={'q':q}
        for anchor,halo in g['photometry'].items():
            m=halo['mass_msun'][1]
            c=halo['nominal_c']
            rv=halo['nominal_r_kpc']
            def f(x):
                return np.log1p(x)-x/(1+x)
            models[anchor]=np.sqrt(b*b+4.30091727003628e-6*(1-.046/.272)*m*f(r*c/rv)/(f(c)*r))
        for corr in ('diagonal','exponential_1kpc'):
            cov=np.array(obs['circular']['cov_dex2'][corr])
            np.testing.assert_allclose(cov,obs['rotation_fixed_cov']['cov_dex2'][corr])
            for name,pred in models.items():
                for mode in ('rotation_fixed_cov','circular'):
                    gap=2*np.log10(pred/np.array(obs[mode]['speed_kms']))
                    for label,a in [('shape',np.diff(np.eye(7),axis=0)),('bend',w)]:
                        d=a@gap
                        values[h,corr,name,mode,label]=d@np.linalg.solve(a@cov@a.T,d)
    rows=[]
    for name in ('q','sparc_m_l_0p5','zhang_photometry'):
        rows.append([fixed(np.sqrt(values[(64,1024),'diagonal',name,mode,metric]))
             for mode,metric in [('rotation_fixed_cov','shape'),('circular','shape'),('circular','bend')]])
    check('observed',rows,1)
    rows=[]
    for h in [(64,256),(64,512),(64,1024),(128,1024)]:
        row=list(map(str,h))
        for corr in ('diagonal','exponential_1kpc'):
            for mode in ('rotation_fixed_cov','circular'):
                row.append(fixed(values[h,corr,'zhang_photometry',mode,'shape']-values[h,corr,'q',mode,'shape']))
        rows.append(row)
    check('pressure-endpoints',rows)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    contrasts()
    spiral()
    dwarf()
    assert len(result)==8 and len(re.findall(r'\\label\{tab:',tex))==8
    with open('tables.json','x') as f:
        json.dump(result,f,indent=2)
