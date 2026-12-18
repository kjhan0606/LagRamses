"""Project the scalar approximation and full fields onto archived six-ring contrasts."""
import json,csv
from pathlib import Path
import numpy as np

root=Path('provenance/results')
def read(path):
    return json.loads((root/path).read_text())
def get(items,t=.05):
    match,=[p for p in items if p['tolerance_dex']==t]
    return match
M=3.0856775814913673e19
table=[]
joint=[]
def project(name,case,r,B,Q,pairs,H,reference):
    r,B,Q=map(np.asarray,(r,B,Q))
    assert np.all(np.diff(r)>0) and np.all(B>0) and np.all(Q>0)
    g=B*1.e6/(r*M)
    A=.5*(g+np.sqrt(g*g+4*1.2e-10*g))
    np.testing.assert_allclose(A*A/(A+1.2e-10),g,rtol=1e-12,atol=0)
    W=np.zeros((len(pairs),len(r)))
    sig=np.zeros_like(r)
    vals=np.zeros_like(r)
    for i,o in enumerate(pairs):
        ix=np.searchsorted(r,o['radii_kpc'])
        np.testing.assert_array_equal(r[ix],o['radii_kpc'])
        assert len(np.unique(ix))==6
        W[i,ix]=o['weights']
        for j,v,e in zip(ix,o['v_km_s'],o['errors_km_s'],strict=True):
            assert vals[j] in (0,v) and v>0 and e>0
            vals[j]=v
            err=2*e/(v*np.log(10))
            assert sig[j] in (0,err)
            sig[j]=err
        np.testing.assert_allclose(W[i]@np.vander(np.log10(r),3),0,atol=1e-12)
        np.testing.assert_allclose(2*W[i,ix]@np.log10(vals[ix]),o['observed_dex'],atol=1e-12)
        np.testing.assert_allclose(np.linalg.norm(W[i]*sig),o['linear_diagonal_dex'],rtol=1e-10)
        offset=np.log10(g[ix[4]]/g[ix[1]])
        assert abs(offset)<=.05+1e-12, (name,case,offset)
        q=2*W[i]@np.log10(Q)
        a=W[i]@np.log10(A)
        gap=H[i]
        np.testing.assert_allclose(q,reference[i]['qumond_dex'],rtol=0,atol=2e-12)
        np.testing.assert_allclose(q-np.asarray(reference[i]['nfw_dex']),gap,rtol=0,atol=2e-12)
        assert abs(offset)<= (case if name=='NGC7793' else .05)+1e-12
        table.append([name,case,i+1,*r[ix[[1,4]]],offset,q,a,q-a,o['linear_diagonal_dex'],
                      min(gap),max(gap),np.sum(np.abs(gap)>np.abs(gap-(q-a))),len(gap)])
    d=W@(2*np.log10(Q)-np.log10(A))
    for length in (0,.5,2):
        C=np.eye(len(r))
        if length:
            C=.5*(C+np.exp(-abs(r[:,None]-r[None,:])/length))
        F=(W*sig)@np.linalg.cholesky(C)
        u,s,v=np.linalg.svd(F,full_matrices=False)
        keep=s>s[0]*1e-11
        z=(u[:,keep].T@d)/s[keep]
        np.testing.assert_allclose(F@(v[keep].T@z),d,atol=1e-12)
        independent=d@np.linalg.pinv(F@F.T,hermitian=True)@d
        np.testing.assert_allclose(z@z,independent,rtol=1e-9,atol=1e-14)
        # Each column uses a single halo assignment for every radius.
        G=np.asarray(H)
        obs_q=np.array([p['observed_dex'] for p in pairs])-2*W@np.log10(Q)
        def distance(X):
            X=np.asarray(X).reshape(len(d),-1)
            Y=(u[:,keep].T@X)/s[keep,None]
            np.testing.assert_allclose(F@(v[keep].T@Y),X,atol=2e-12,rtol=0)
            return np.linalg.norm(Y,axis=0)
        qn=distance(G)
        an=distance(G-d[:,None])
        on=distance(G+obs_q[:,None])
        oq,oa=distance(obs_q)[0],distance(obs_q+d)[0]
        joint.append([name,case,length,len(qn),min(qn),max(qn),min(an),max(an),
                      sum(qn>an),oq,oa,min(on),max(on)])
        print(name,case,'pairs,rank,rings,ell,D',len(pairs),sum(keep),sum(sig>0),length,np.linalg.norm(z))

terms=list(csv.DictReader(open(root/'rar_pilot_mesh_1753368/terms.csv')))
def gaps(label):
    return np.array([float(t['new_gap']) for t in terms if t['case']==label+'_125to62.5'])
for ml in (.5,.7):
    raw=read(f'ngc2403_table2_1751183/mesh_{ml}.json')
    x,=[x for x in raw['grids'] if x['cell_kpc']==.0625]
    r=np.array(x['spherical_radii_kpc'])
    B,Q=[np.array(x[t+'_midplane_m_s2'])*r*M/1.e6 for t in ('newtonian','qumond')]
    obs=read('ngc2403_bend_data_1749496/bends.json')['observation']
    ref={k:raw['bends'][k][-1] for k in ('qumond_dex','nfw_dex')}
    project('NGC2403',ml,r,B,np.sqrt(Q),[obs],[gaps(f'NGC2403_ml{ml}')],[ref])
d=read('ddo154_force_grid_1749719/bends.json')
pairs=get(d['common'])['common_pairs']
obs=[]
for p in pairs:
    o,=[v['observation'] for v in get(d['settings'][0]['bends']['scan'])['pairs']
         if all(v[k]==p[k] for k in ('inner_kpc','outer_kpc','stride'))]
    obs.append(o)
for h in (.2,.65):
    x,=[a for a in read('ddo154_algebraic_1778186/summary.json')['cases'] if (a['height_kpc'],a['box_kpc'],a['mesh'])==(h,64,1024)]
    def selected(a):
        return (a['height_kpc'],a['box_kpc'],a['mesh'])==(h,64,1024)
    y,=filter(selected,read('ddo154_force_grid_1753354/ring_fields.json'))
    for k,l in zip(('radii_kpc','baryon_kms','q_kms'),('radii_kpc','baryon_kms','qumond_kms')):
        np.testing.assert_allclose(x[k],y[l],atol=1e-10,rtol=0)
    z,=filter(selected,d['settings'])
    ref=[]
    for p in pairs:
        match,=[a for a in get(z['bends']['scan'])['pairs']
                if all(a[k]==p[k] for k in ('inner_kpc','outer_kpc','stride'))]
        ref.append(match)
    project('DDO154',h,x['radii_kpc'],np.square(x['baryon_kms']),x['q_kms'],obs,
            [gaps(f'DDO154_pair{j}_h{h}') for j in (1,2)],ref)
    # Same seven angular rings. Keep each reduction separate.
    with open(root/'ddo154_observed_1778230/rings.csv') as stream:
        rings=[row for row in csv.DictReader(stream) if float(row['height_kpc'])==h]
    np.testing.assert_array_equal([float(row['radius_kpc']) for row in rings],x['radii_kpc'])
    np.testing.assert_allclose([float(row['qumond_kms']) for row in rings],x['q_kms'],rtol=0,atol=1e-10)
    lookup={float(row['radius_kpc']):row for row in rings}
    for kind in ('rotation','circular'):
        alt=[]
        for o in obs:
            rows=[lookup[r] for r in o['radii_kpc']]
            v=np.array([float(row[kind+'_kms']) for row in rows])
            e=np.array([float(row[kind+'_error_kms']) for row in rows])
            w=np.array(o['weights'])
            alt.append(dict(radii_kpc=o['radii_kpc'],weights=w,v_km_s=v,errors_km_s=e,
                            observed_dex=w@np.log10(v*v),
                            linear_diagonal_dex=np.sqrt(np.sum((2*w*e/v)**2))/np.log(10)))
        project('DDO154_Iorio_'+kind,h,x['radii_kpc'],np.square(x['baryon_kms']),x['q_kms'],alt,
                [gaps(f'DDO154_pair{j}_h{h}') for j in (1,2)],ref)
for t in (.03,.05):
    x=get(read('rar_pilot_curvature_1758956/profile.json')['scan'],t)
    pairs=get(read('ngc7793_bend_data_1749720/bends.json')['scan'],t)['pairs']
    assert all(p['tracer']=='Dicaire2008_T3_Halpha_36cm' for p in pairs)
    project('NGC7793',t,x['radii_kpc'],x['baryon_v2'],x['qumond_kms'],[p['observation'] for p in pairs],
            [np.array(p['qumond_minus_nfw_dex']) for p in pairs],pairs)
with open('pairs.csv','x') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow('galaxy case pair inner outer offset q alg q_minus_alg sigma min_q_nfw max_q_nfw increased haloes'.split())
    w.writerows(table)

with open('joint.csv','x') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow('galaxy case ell haloes qn_min qn_max an_min an_max increased obs_q obs_alg obs_n_min obs_n_max'.split())
    w.writerows(joint)
