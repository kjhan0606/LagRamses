"""Conditional intrinsic circular-speed contrasts. No kinematic inputs."""
from pathlib import Path
import numpy as np
from scipy.special import ndtr, logsumexp
from scipy.spatial.distance import cdist
import rar_paper2_wallaby_nfw as w

base=Path("provenance/results")
d=base/"rar_p2_j100426_1778614"
source,=w.read(d/"source.csv")
assert source['name']=='WALLABY J100426-282638' and float(source['qflag'])==4
meta,=[r for r in w.read(base/'rar_p2_wallaby_audit_1768732/map_audit.csv')
       if (r['name'],r['team_release'])==(source['name'],source['team_release'])]
assert meta['redshift']==source['redshift']
rng=np.random.default_rng(20261219)
da,zcmb,mode=w.distance_draws(meta,dict(group_pgc='unknown'),{},rng,
                            w.FlatLambdaCDM(H0=100*w.H,Om0=w.OM,Ob0=w.OB),{})
assert mode=='cmb_flow_300kms_conditional' and da.min()>0
lm,sig,ab=np.loadtxt(base/'rar_p2_wallaby_nfw_1769197/hmf.csv',delimiter=',',skiprows=1).T
assert len(lm)==701 and np.all(ab>0)
print('CMB redshift, distance p16/50/84 Mpc',zcmb,w.quantiles(da))
speed=[]
shape=[]
library={}
circular={}
def quant(row,key,v):
    row.update({key+'_'+k:x for k,x in zip(['p16','p50','p84'],w.quantiles(v),strict=True)})
for prior in w.PRIORS:
    st,=[r for r in w.read(d/'stellar_mass_summary.csv') if r['prior']==prior and r['template_lines']=='1']
    stars=float(st['enclosed_stellar_mass_per_DA_Mpc2'])*da**2
    mass,i=w.halo_draws(stars,lm,ab,rng,.15)
    conc=10**(.905-.101*np.log10(mass*w.H/1e12)+.11*rng.standard_normal(w.DRAWS))
    print(prior,'log10 M200c',w.quantiles(np.log10(mass)),'abundance extrapolation',np.mean((sig[i]>4)|(sig[i]<.4)))
    for mesh,box,height in [(512,32,.1),(256,32,.1),(512,64,.1),(256,32,.2)]:
        rows=[v for v in w.read(d/'accelerations.csv') if v['prior']==prior and
              (int(v['full_nmesh']),float(v['full_box_beams']),float(v['star_height_beams']))==(mesh,box,height)]
        def field(name):
            return np.array([float(r[name]) for r in rows])
        np.testing.assert_allclose(field('radius_beams'),np.arange(5)+.5)
        radius=da[:,None]*1e3/w.ARCSEC*field('radius_arcsec')
        dark,r200=w.nfw_speed_squared(mass,conc,radius)
        q=np.sqrt(field('g_qumond_m_s2')*radius*w.KPC_M/1e6)
        n=np.sqrt(field('g_baryon_m_s2')*radius*w.KPC_M/1e6+dark)
        assert np.isfinite([q,n]).all()
        info=dict(prior=prior,mesh=mesh,box=box,height=height)
        fine=(mesh,box)==(512,32)
        if fine:
            circular[prior]=np.stack([q,n])
            print('fraction outside R200',np.mean(radius[:,-1]>r200))
            for j,x in enumerate(field('radius_arcsec')):
                item=dict(**info,arcsec=x)
                for key,v in [('Q',q),('NFW',n),('Q_minus_NFW',q-n)]:
                    quant(item,key,v[:,j])
                speed.append(item)
        for drop in (0,1):
            k=5-drop
            diff=np.diff(np.eye(k),n=3,axis=0)
            basis=np.linalg.qr(diff.T)[0]
            np.testing.assert_allclose(np.vander(np.arange(k),3).T@basis,0,atol=1e-12)
            delta=(q-n)[:,drop:]
            length=np.linalg.norm(delta@basis,axis=1)
            third=delta@diff.T
            np.testing.assert_allclose(length**2,np.sum(third*np.linalg.solve(diff@diff.T,third.T).T,axis=1),atol=1e-10)
            item=dict(**info,rings=k)
            quant(item,'raw_rms',np.sqrt(np.mean(delta**2,axis=1)))
            quant(item,'local_rms',length/np.sqrt(k))
            for noise in (1,2,5):
                item[f'known_{noise}']=ndtr(length/(2*noise)).mean()
            shape.append(item)
            if fine:
                library[k,prior]=np.stack([q[:,drop:]@basis,n[:,drop:]@basis])
w.write(Path('speeds.csv'),speed)
w.write(Path('shape.csv'),shape)

# First half of draws defines each likelihood, second half supplies held-out
# mocks. Use the same mixture over stellar prescriptions in both models.
half=w.DRAWS//2
def likelihood(y,templates,s):
    return np.concatenate([logsumexp(-.5*cdist(chunk,templates,'sqeuclidean')/s**2,axis=1)
                           for chunk in np.array_split(y,32)])
scores=[]
for k in (5,4):
    lib=np.concatenate([library[k,p][:,:half] for p in w.PRIORS],axis=1)
    test=np.concatenate([library[k,p][:,half:] for p in w.PRIORS],axis=1)
    e=rng.standard_normal(test.shape)
    for s in (1,2,5):
        y=(test+s*e).reshape(-1,k-3)
        labels=(likelihood(y,lib[0],s)>likelihood(y,lib[1],s)).reshape(2,-1)
        for j,p in enumerate(w.PRIORS):
            a,b=labels[:,j*half:(j+1)*half].mean(axis=1)
            scores.append(dict(rings=k,noise_kms=s,truth_prior=p,per_model=half,
                               correct_q=a,correct_nfw=1-b,balanced=(a+1-b)/2))
w.write(Path('scores.csv'),scores)
