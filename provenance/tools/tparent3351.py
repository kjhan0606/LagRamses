"""Mass-only NGC 3351 parent candidates and angular sampling limits."""
from pathlib import Path
import json
import h5py
import numpy as np
from scipy.spatial import cKDTree
from scipy.integrate import quad
from lcdm_z0_candidate_lagrangian_trace import convert_200c_profile
from ngc2403_external_halo import halo_parameters, nfw_f
from vla_angst_metadata import ROOT, read_csv, write_csv

assert __debug__
base = Path('/gpfs/kjhan/RAR_QUMOND/analysis/lcdm_z0_so_m200_1271672')
meta = json.loads((base/'summary.json').read_text())
mass = meta['particle_mass_msun']
pool = {int(v['group_id']):v for v in read_csv(base/'candidate_m200c.csv')
        if v['status']=='measured_but_provisional' and v['n200c_500_particle_flag'].lower()=='true'}
assert len(pool)==830
parent = ROOT/'tfield3351_1764227'
stellar, = [float(v['unit_stars']) for v in read_csv(parent/'sources.csv')
            if v['iso']=='1_25p5' and v['t']=='0.2']
with h5py.File(meta['snapshot']) as h:
    attr = h['header'].attrs
    length = np.asarray(attr['boxlen_ini']).item()*1e5/np.asarray(attr['h0']).item()
    assert abs(length-25000/.6736)<.01 and abs(np.asarray(attr['aexp']).item()-1)<1e-8
    xyz = np.column_stack([h['particles'][f'x_{j}'][:] for j in (1,2,3)]).astype(float)
    assert xyz.shape==(256**3,3)
tree = cKDTree(xyz,boxsize=1.)
rows,summary,budgets = [],[],[]


def delta(x,r):
    d = xyz[tree.query_ball_point(x,r/length)]-x
    return (d-np.rint(d))*length


def shrink(x,r):
    initial = x.copy()
    for _ in range(50):
        d = delta(x,r)
        if len(d)<128:
            break
        x = (x+d.mean(axis=0)/length)%1.
        r *= .8
    else:
        raise ValueError('No shrinking stop')
    shift = x-initial
    return x,np.linalg.norm(shift-np.rint(shift))*length


for ml in (.5,.7):
    rr = [v for v in read_csv(parent/'rings.csv') if v['kind']=='none' and float(v['ml'])==ml]
    r = np.array([float(v['kpc']) for v in rr])
    m,r200,c = halo_parameters(ml*stellar,0.,0.)
    np.testing.assert_allclose(m,float(rr[0]['m200']))
    target,_ = convert_200c_profile(m,r200,c,meta['parent_h0_km_s_mpc'])
    def score(g):
        return abs(np.log(float(pool[g]['m200c_msun'])/target)),g
    ids = sorted(pool,key=score)[:12]
    for rank,g in enumerate(ids,1):
        rec = pool[g]
        x = np.array([float(rec['center_'+s+'_box']) for s in 'xyz'])
        radius = 1e3*float(rec['r200c_mpc'])
        for center,(origin,shift) in [('hop',(x,0.)),('shrink',shrink(x,radius))]:
            dist = np.linalg.norm(delta(origin,r[2]),axis=1)
            bins = np.histogram(dist,[0,.4*r[0],*r])[0]
            assert sum(bins)==len(dist)
            rows.append(dict(ml=ml,target=target,rank=rank,group=g,m200=float(rec['m200c_msun']),
                             r200=radius,n200=float(rec['n200c_equiv']),center=center,shift=shift,
                             core=bins[0],shell0=bins[2],shell1=bins[3],shell2=bins[1],total=len(dist)))
    for center in ('hop','shrink'):
        sub = [v for v in rows if v['ml']==ml and v['center']==center]
        for col in ('m200','n200','shift','core','shell0','shell1','shell2','total'):
            a = np.array([v[col] for v in sub])
            summary.append(dict(ml=ml,center=center,key=col,minimum=min(a),median=np.median(a),maximum=max(a)))
    for shell,(lo,hi) in enumerate([(r[0],r[1]),(r[1],r[2]),(.4*r[0],r[0])]):
        rs = r200/c
        frac = (nfw_f(hi/rs)-nfw_f(lo/rs))/nfw_f(c)
        # E[w^2] for the sin² radial envelope under the NFW shell PDF
        w2 = quad(lambda x:x/(rs+x)**2*np.sin(np.pi*(x-lo)/(hi-lo))**4,lo,hi)[0]/(frac*nfw_f(c))
        for order in (1,3,5,9,15,25):
            u2 = quad(lambda z:(1-z*z)**order,0,1)[0]
            # c_hat = 2 mean[w (x-i y)^m] / E[w² sin^(2m)theta] on the unit sphere
            for level in (8,11,12,13):
                n = m*frac/mass*8**(level-8)
                budgets.append(dict(ml=ml,shell=shell,lo=lo,hi=hi,order=order,level=level,
                                    n=n,w2=w2,u2=u2,rms=2/np.sqrt(n*w2*u2),
                                    n_for_002=int(np.ceil(4/(.02**2*w2*u2)))))
assert len(rows)==48 and len(budgets)==144
for name,table in [('counts',rows),('summary',summary),('budget',budgets)]:
    write_csv(Path(name+'.csv'),table)
