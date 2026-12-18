"""Does solving for the 3D field increase separation from the assigned NFW curves?"""
import csv,json
from pathlib import Path
import numpy as np
from ngc2403_mesh_shape import replace_fields,key,M_PER_KPC
from ngc2403_joint_shape import model_profiles,ring_covariances,shape_coordinates,contrasts,scores

rings,halo=[np.genfromtxt(k+'.csv',delimiter=',',names=True) for k in ('rings','halo')]
with open('resolution.csv') as f:
    ref={key(row):row for row in csv.DictReader(f)}
assert len(ref)==270
rows=[]
curves=[]
norm=np.linalg.norm
for mesh,tag in [(2048,'125pc'),(4096,'62p5pc')]:
    tab=rings.copy()
    for ml in (.5,.7):
        replace_fields(tab,json.loads(Path(f'mesh_{ml}.json').read_text()),ml,mesh)
    r,v,e,profiles=model_profiles(tab,halo)
    obs=2*np.log10(v)-np.log10(r)
    seen=set()
    for ml in (.5,.7):
        data=np.sort(tab[tab['stellar_ml']==ml],order='radius_kpc')
        np.testing.assert_array_equal(data['radius_kpc'],r)
        g=data['vbar']**2*1e6/(r*M_PER_KPC)
        assert np.all(g>0)
        ga=.5*(g+np.sqrt(g*g+4*1.2e-10*g))
        np.testing.assert_allclose(ga*ga/(ga+1.2e-10),g,atol=0,rtol=1e-13)
        va=np.sqrt(ga*r*M_PER_KPC)/1e3
        alg=2*np.log10(va)-np.log10(r)
        for i,rad in enumerate(r):
            curves.append(dict(mesh=mesh,ml=ml,r_kpc=rad,vbar=data['vbar'][i],q=data['vqumond'][i],
                         algebraic=va[i],observed=v[i],sigma=e[i],q_minus_alg=data['vqumond'][i]-va[i]))
        for width,origin in [(0,0),(2,0),(2,1),(4,0),(4,2)]:
            W,_=contrasts(r,width or None,origin)
            for corr,C in ring_covariances(r,2*e/(np.log(10)*v)).items():
                T=shape_coordinates(W,np.linalg.cholesky(C))
                np.testing.assert_allclose(T@C@T.T,np.eye(len(T)),atol=1e-10)
                for m,s,c,q,n in profiles:
                    if ml!=m:continue
                    label=(width,origin,m,s,c,corr)
                    saved=ref[label]
                    seen.add(label)
                    base=scores(T,obs,q,n)
                    for name,score in base.items():
                        np.testing.assert_allclose(score,float(saved[name+'_'+tag]),atol=1e-7,rtol=1e-8)
                    x,y=T@(q-alg),T@(alg-n)
                    d=base['model_distance']
                    np.testing.assert_allclose(d*d,x@x+y@y+2*x@y,atol=1e-11)
                    rows.append(dict(mesh=mesh,ml=ml,width=width,origin=origin,corr=corr,stellar_offset=s,
                        concentration_offset=c,rank=len(T),q_alg=norm(x),alg_nfw=norm(y),q_nfw=d,
                        change=d-norm(y),cosine=x@y/(norm(x)*norm(y)),
                        chi2_alg=norm(T@(obs-alg))**2,chi2_q=base['chi2_qumond'],chi2_nfw=base['chi2_nfw']))
    assert seen==set(ref)
for name,items in [('curves',curves),('distances',rows)]:
    with open(name+'.csv','x') as f:
        w=csv.DictWriter(f,fieldnames=items[0],lineterminator='\n')
        w.writeheader()
        w.writerows(items)
for m in (.5,.7):
    coarse,fine=[np.array([z['q_minus_alg'] for z in curves if z['ml']==m and z['mesh']==k]) for k in (2048,4096)]
    print(m,'speed min max radius_at_max_abs mesh_shift',fine.min(),fine.max(),r[np.argmax(abs(fine))],max(abs(fine-coarse)))
    for width in (0,2,4):
        subset=[z for z in rows if z['mesh']==4096 and z['ml']==m and z['width']==width]
        print(m,width,'increase',sum(z['change']>0 for z in subset),'of',len(subset))
        for name in ['q_alg','alg_nfw','q_nfw','change','cosine']:
            vals=[z[name] for z in subset]
            print(name,min(vals),max(vals))
        if not width:
            nom,=[z for z in subset if z['corr']==z['stellar_offset']==z['concentration_offset']==0]
            print('nominal',nom['rank'],nom['chi2_q'],nom['chi2_alg'],nom['chi2_nfw'])
