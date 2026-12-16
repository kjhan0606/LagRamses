"""Mass-only NGC 3351 parent candidates and angular sampling limits."""
from pathlib import Path
import json
import h5py
import numpy as np
from scipy.spatial import cKDTree
from scipy.special import roots_legendre, eval_legendre
from lcdm_z0_candidate_lagrangian_trace import convert_200c_profile
from ngc2403_external_halo import G,M_PER_KPC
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


counts = read_csv(ROOT/'tparent3351_1764368'/'counts.csv')
signals = read_csv(ROOT/'tshot3351_1764374'/'noise.csv')
T = np.array([[-1.,2.,-1.],[-1.,0.,1.]])/np.sqrt([[6.],[2.]])
# Integrate over all possible disc directions by exact product quadrature.
z,weights = roots_legendre(11)
angle = np.arange(22)*np.pi/11
Z,P = np.meshgrid(z,angle,indexing='ij')
directions = np.array([np.sqrt(1-Z**2)*np.cos(P),np.sqrt(1-Z**2)*np.sin(P),Z]).reshape(3,-1)
wt = np.repeat(weights/44,22)
np.testing.assert_allclose((directions*wt)@directions.T,np.eye(3)/3,atol=1e-13)
units = G*mass*1e16/M_PER_KPC
cuts = (.125,.25,.5,1.)


def forces(dx,r,rc):
    dist = np.linalg.norm(dx,axis=1)
    groups = np.searchsorted(rc,dist,side='right')-1
    use = groups>=0
    dist,dx,groups = dist[use],dx[use],groups[use]
    assert dist.min()>4*r[-1]
    moments = np.zeros((len(rc),4,len(wt)))
    shot = np.zeros(len(rc))
    bound = np.zeros(len(rc))
    exact = np.zeros((len(rc),2))
    counts = np.bincount(groups,minlength=len(rc))
    for j in range(len(rc)):
        a = groups==j
        s = dist[a]
        u = dx[a]/s[:,None]
        for i in range(0,len(s),2048):
            b = slice(i,i+2048)
            dots = u[b]@directions
            for l in (3,5,7,9):
                moments[j,(l-3)//2] += (r[-1]/s[b])**(l+1)@eval_legendre(l,dots)
        for l in (3,5,7,9):
            v = -l*units*(T@(r**(l-1)))
            shot[j] += (v@v)*np.sum(s**(-2*l-2))/(2*(2*l+1))
        # Sum all degrees from 11 upward with absolute Legendre values <=1.
        q = r[-1]/s
        bound[j] = units*np.sum(q**10*(11-10*q)/(1-q)**2/s**2)*abs(T).sum(axis=1).max()
        def ray(sign):
            dot = sign*u[:,0]*s
            d = np.sqrt(r[:,None]**2+s**2-2*r[:,None]*dot)
            return units*((r[:,None]-dot)/d**3).sum(axis=1)
        exact[j] = T@((ray(1)-ray(-1))/2)
    for j in range(len(rc)):
        a = moments[j:].sum(axis=0)
        components = np.stack([-l*units*(T@((r/r[-1])**(l-1)))[:,None]*v/r[-1]**2
                               for l,v in zip((3,5,7,9),a)])
        power = ((components**2)@wt).mean(axis=1)
        total = components.sum(axis=0)
        np.testing.assert_allclose(((total**2)@wt).mean(),power.sum(),rtol=1e-10)
        axis = (z.size//2)*len(angle)
        assert np.max(abs(total[:,axis]-exact[j:].sum(axis=0)))<=bound[j:].sum()+1e-12
        yield counts[j:].sum(),np.sqrt(power.sum()),np.sqrt(shot[j:].sum()),bound[j:].sum(),power[0]/power.sum()


for entry in counts:
    ml = float(entry['ml'])
    g = int(entry['group'])
    rec = pool[g]
    x = np.array([float(rec['center_'+s+'_box']) for s in 'xyz'])
    radius = float(entry['r200'])
    if entry['center']=='shrink':
        x,shift = shrink(x,radius)
        np.testing.assert_allclose(shift,float(entry['shift']))
    r = np.array([float(v['kpc']) for v in read_csv(parent/'rings.csv')
                  if v['kind']=='none' and float(v['ml'])==ml])
    signal = min(float(v['signal']) for v in signals if float(v['ml'])==ml)
    d = delta(x,1000.)
    assert (np.linalg.norm(d,axis=1)<=r[-1]).sum()==int(entry['total'])
    for cut,(n,value,shot,bound,p3) in zip(cuts,forces(d,r,radius*np.array(cuts)),strict=True):
        rows.append(dict(ml=ml,group=g,center=entry['center'],cut=cut,inner_kpc=cut*radius,count=n,
                         rms=value,isotropic_rms=shot,bound=bound,degree3_fraction=p3,
                         over_signal=value/signal,shot_over_signal=shot/signal,bound_over_signal=bound/signal))
for center in ('hop','shrink'):
    for cut in cuts:
        sub = [v for v in rows if v['center']==center and v['cut']==cut]
        assert len(sub)==24
        for key in ('inner_kpc','count','over_signal','shot_over_signal','bound_over_signal','degree3_fraction'):
            a = [v[key] for v in sub]
            summary.append(dict(center=center,cut=cut,key=key,minimum=min(a),median=np.median(a),maximum=max(a)))
write_csv(Path('tides.csv'),rows)
write_csv(Path('summary.csv'),summary)
