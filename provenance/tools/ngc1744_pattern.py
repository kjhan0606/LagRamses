"""Independent beam projection of an evolved tracer in NGC 1744."""
from multiprocessing import get_context
from pathlib import Path
import csv
import json
import sys
import numpy as np
from ngc1744_annulus import (K,R,S,profile,forces,dm_v2,evolve,beam_weights,
                             covariance,gas_pair,save,map_coordinates)
from ngc1744_centre_grids import check_grid,GRIDS

phi = np.arange(64)*np.pi/32
unit = np.stack((np.cos(phi),np.sin(phi)),1)
basis = np.stack((np.cos(phi),np.cos(3*phi),np.sin(3*phi)))/32
X = np.column_stack((np.ones(6),R-R.mean()))


def observation(tracer,beam,a,n):
    theta = np.arange(n)*2*np.pi/n
    with np.load(tracer) as z:
        p = np.column_stack((z['major_arcsec'],z['minor_arcsec']))
        f = z['hi_msun']
    with np.load(tracer.with_name('r10_t00.npz')) as z:
        xy = z['major_arcsec']+1j*z['minor_arcsec']
        mass = z['hi_msun']
    observed = []
    for r in R:
        sel = (abs(xy)>=r-8)&(abs(xy)<r+8)
        observed.append(2*np.average(np.exp(2j*np.angle(xy[sel])),weights=mass[sel]))
    cov = {m['configuration']:covariance(m) for m in json.loads(beam.read_text())['maps']}
    targets = R[:,None,None]*unit
    W,ok = beam_weights(p,f,targets,cov['r10_t00']-cov['r00_t00'])
    rr = np.linalg.norm(p,axis=1)
    take = (rr>=a[0])&(rr<=a[-1])
    norm = W@take.astype(float)
    assert ok.all() and norm.min()>.995
    W = W[:,take]
    angle = np.arctan2(p[take,1],p[take,0])
    idx = np.stack(((rr[take]-a[0])/(a[1]-a[0]),1+np.mod(angle,2*np.pi)*n/(2*np.pi)))
    pol = a[:,None,None]*np.stack((np.cos(theta),np.sin(theta)),1)
    # Integrate the smoothed density over each 16 arcsec bin with the polar Jacobian.
    radii = R[:,None]+np.arange(-6,8,4)
    nodes = radii[:,:,None,None]*unit
    area = np.repeat(a,n)
    B,valid = beam_weights(pol.reshape(-1,2),area,np.vstack((targets,nodes.reshape(-1,64,2))),cov['r10_t00'])
    assert valid.all()
    np.testing.assert_allclose(B@np.ones(len(area)),1.,atol=1e-12)
    def view(u,v,d):
        ur,vt = [map_coordinates(np.pad(b,((0,0),(1,1)),mode='wrap'),idx,order=1,cval=np.nan) for b in (u,v)]
        fixed = ((W@(S*(ur*np.sin(angle)+vt*np.cos(angle))))/norm).reshape(6,64)@basis.T
        los = S*(u*np.sin(theta)+v*np.cos(theta))
        intensity = B@d.ravel()
        assert intensity.min()>0
        centroid = (B[:384]@(d*los).ravel())/intensity[:384]
        live = centroid.reshape(6,64)@basis.T
        m = (intensity[384:].reshape(6,4,64)*radii[:,:,None]).sum(1)
        mode = 2*(m@np.exp(2j*phi))/m.sum(1)
        return fixed,live,mode
    return profile(p,f),view,np.array(observed)


def rms(v):
    return np.sqrt(np.mean(np.abs(v)**2))


def run(args,case='A',damping=.5,spacing=2,steps=48,halo_m2=None):
    if spacing not in (1,2,4) or steps<=0:
        raise ValueError('Invalid gas mesh or step count')
    a = np.arange(64.,257.,spacing)
    n = 256//spacing
    if case not in ('A','B','C','D') or not np.isfinite(damping) or damping<0:
        raise ValueError('Invalid stellar case or damping')
    grid,root,pattern,tracer,beam,old,blocks = args
    report = json.loads((root/case/'fields/report.json').read_text())
    gas_pair(root/case/'source/sources.json',tracer,report)
    f,view,obs = observation(tracer,beam,a,n)
    audit,rows,summary = [],[],[]
    data = {}
    meta = dict(grid=grid,pattern=pattern)
    for law,key in [('q','resolved_qumond'),('h','resolved_newton')]:
        with np.load(root/case/'fields/planes.npz') as z:
            mono,force = forces(z[key],report,a)
        if law=='h' and halo_m2 is not None:
            if halo_m2.shape!=force[2].shape or not np.isfinite(halo_m2).all():
                raise ValueError('Invalid halo quadrupole')
            force[2] = force[2]+halo_m2
        halo = np.zeros_like(a) if law=='q' else dm_v2(a*K,report['m200_msun'],report['r200_kpc'],report['c200'])
        density = []
        d,slope = f(a[:,None])
        v = np.sqrt(mono*a*K+halo-64*slope[:,0])
        init = np.broadcast_to(v[:,None],(len(a),n))
        data[law,0] = view(np.zeros_like(init),init,np.broadcast_to(d,init.shape))
        def project(u,v):
            return view(u,v,density.pop())
        for result,check in evolve(a,n,mono,force,halo,f,1.,blocks,True,min_steps=steps,projector=project,
                KPC=K,SINE=S,RINGS=R,density_observer=density.append,pattern=pattern,damping=damping):
            data[law,check['myr']] = result
            audit.append(dict(**meta,law=law,**check))
        assert not density
    baseline = rms(data['q',0][2]-obs)
    for t in range(0,blocks*10+1,10):
        q,h = data['q',t],data['h',t]
        stat = dict(**meta,myr=t,initial_error=baseline)
        for law,v in [('q',q),('h',h)]:
            stat[law+'_density_error'] = rms(v[2]-obs)
            stat[law+'_relative'] = rms(v[2]-obs)/baseline
            stat[law+'_weight_shift'] = rms(v[0][:,1:]-v[1][:,1:])
            for i,r in enumerate(R):
                rows.append(dict(**meta,myr=t,law=law,r=r,obs_c=obs[i].real,obs_s=obs[i].imag,
                                 model_c=v[2][i].real,model_s=v[2][i].imag,
                                 fixed1=v[0][i,0],fixed3c=v[0][i,1],fixed3s=v[0][i,2],
                                 live1=v[1][i,0],live3c=v[1][i,1],live3s=v[1][i,2]))
            if grid=='base' and pattern==10 and t<=90:
                np.testing.assert_allclose(v[0],old[law,t],atol=1e-10,rtol=0)
        for k,name in enumerate(('fixed','live')):
            assert min(q[k][:,0].min(),h[k][:,0].min())>0
            scale = np.exp(X@np.linalg.lstsq(X,np.log(q[k][:,0]/h[k][:,0]),rcond=None)[0])
            gap = q[k]-h[k]*scale[:,None]
            stat[name+'_third'] = rms(gap[:,1:])
            stat[name+'_shape'] = rms(gap[:,0])/np.sqrt(2)
        summary.append(stat)
    return audit,rows,summary


def main(base,beam,out,blocks=9):
    assert blocks in (9,18)
    out.mkdir()
    roots = [base/'ngc1744_centres_1751479/products']+[base/'ngc1744_centre_grids_1751504/products'/k for k in ('fine','wide')]
    reference = check_grid(roots[0],GRIDS[0])
    for root,g in zip(roots,GRIDS,strict=True):
        check_grid(root,g,reference)
    old = {}
    with (base/'ngc1744_annulus_1757684/products/rings.csv').open() as file:
        for row in csv.DictReader(file):
            if row['da']=='2':
                for law in ('q','h'):
                    old.setdefault((law,int(row['myr'])),[]).append([float(row[law+k]) for k in ('1','c','s')])
    tracer = base/'ngc1744_disc_1751472/measured/r00_t00.npz'
    jobs = [(grid,root,w,tracer,beam,old,blocks) for grid,root in zip(('base','fine','wide'),roots) for w in (0,10,20)]
    with get_context('spawn').Pool(3) as pool:
        results = pool.map(run,jobs)
    for j,(name,size) in enumerate([('checks',18*blocks),('rings',108*(blocks+1)),('summary',9*(blocks+1))]):
        rows = [v for result in results for v in result[j]]
        assert len(rows)==size
        save(out/(name+'.csv'),rows)
    for row in rows:
        if row['myr'] in (30,60,90):
            print(row['grid'],row['pattern'],row['myr'],*[round(row[k],4) for k in
                 ('q_relative','h_relative','fixed_third','live_third','live_shape')])
    for law in ('q','h'):
        print(law,'best ratio',min((v[law+'_relative'],v['grid'],v['pattern'],v['myr']) for v in rows if v['myr']))
    print('both improve',sum(max(v['q_relative'],v['h_relative'])<1 for v in rows if v['myr']))


if __name__=='__main__':
    main(*map(Path,sys.argv[1:4]),blocks=int(sys.argv[4]) if len(sys.argv)>4 else 9)
