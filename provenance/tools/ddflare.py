"""Controlled DDO 154 thickness test at fixed surface density and mean |z|."""
import csv
import json
from pathlib import Path
import numpy as np
from scipy.special import roots_legendre
from analyze_qumond_spherical_reference import UNITS_TIME_S
from ngc2403_fr02_periodic_boxes import FOUR_PI, poisson, phantom_rhs, ring_speeds


def flare(r):
    return .2+.45*r**2/(r**2+3.**2)


def surface(r,gas,cfg):
    lo,hi = cfg['gas_taper_start_code'],cfg['gas_taper_end_code']
    return np.interp(r,*gas.T)*np.clip((hi-r)/(hi-lo),0,1)


def average(gas,cfg,order):
    x,w = roots_legendre(order)
    a,b = gas[:-1,0,None],gas[1:,0,None]
    r = a+(b-a)*(1+x)/2
    weight = r*(b-a)*w*surface(r,gas,cfg)
    return np.average(flare(64*r),weights=weight)


def solve(cfg,stars,gas,ml,radii,mesh,height):
    dx = 1/mesh
    n = mesh//2
    xy = (np.arange(n)+.5)*dx
    radius = np.hypot(xy[:,None],xy[None,:])
    ss = np.interp(radius,*stars.T,right=0)*(ml/cfg['stellar_mass_to_light'])
    sg = surface(radius,gas,cfg)
    h = flare(64*radius) if height is None else np.full_like(radius,height)
    mean = np.average(h,weights=sg)
    unit = cfg['unit_length_cm']
    mass_unit = cfg['unit_density_g_cm3']*unit**3/1.98847e33
    masses = np.array([ss.sum(),sg.sum()])*4*dx**2*mass_unit
    np.testing.assert_allclose(masses,[cfg['stellar_mass_msun']*ml/.5,
                               cfg['gas_mass_msun_including_helium']],rtol=.02)
    # Analytically integrate each exponential over the cell's vertical extent.
    z = xy-dx/2
    def vertical(scale):
        return np.exp(-z/scale)*(-np.expm1(-dx/scale))/(2*dx)
    zs = vertical(cfg['star_exp_scaleheight_code'])
    src = np.zeros((n,n,n))
    maxerr = 0.
    i,j = np.nonzero((sg>0)|(ss>0))
    for k in range(0,len(i),2048):
        ij = i[k:k+2048],j[k:k+2048]
        zg = vertical(h[ij][:,None]/64)
        maxerr = max(maxerr,np.max(abs(2*dx*zg.sum(axis=1)-1)))
        src[ij] = FOUR_PI*(ss[ij][:,None]*zs+sg[ij][:,None]*zg)
    assert maxerr<1e-12 and abs(zs.sum()*2*dx-1)<1e-12
    np.testing.assert_allclose(src.sum()*8*dx**3*mass_unit/FOUR_PI,masses.sum(),rtol=1e-12)
    phi = poisson(src.copy(),4,dx=dx)
    vb = ring_speeds(phi,radii,unit,UNITS_TIME_S,dx=dx)
    phantom_rhs(phi,1.2e-8*UNITS_TIME_S**2/unit,src,dx=dx)
    del phi
    vq = ring_speeds(poisson(src,4,dx=dx),radii,unit,UNITS_TIME_S,dx=dx)
    print(mesh,ml,height,masses,mean,flush=True)
    return np.array([vb,vq]),[*masses,mean,maxerr]


def write(name,header,rows):
    with open(name+'.csv','w') as f:
        out = csv.writer(f,lineterminator='\n')
        out.writerow(header.split())
        out.writerows(rows)


def main():
    cfg = json.loads(Path('source_contract.json').read_text())
    stars,gas = [np.loadtxt(k+'_profile_code.dat',skiprows=1) for k in ('star','hi')]
    avg = average(gas,cfg,32)
    np.testing.assert_allclose(avg,average(gas,cfg,16),atol=1e-8,rtol=0)
    with open('fits.csv') as f:
        anchors = {x['anchor']:float(x['ml']) for x in csv.DictReader(f)}
    with open('curves.csv') as f:
        old = [x for x in csv.DictReader(f) if x['limit']=='4']
    r = np.array([float(x['radius_kpc']) for x in old[:12]])
    np.testing.assert_allclose(r,4040*np.pi/648000*np.arange(60,391,30),rtol=1e-13)
    forces,effects,summary = [],[],[]
    for tag,ml in anchors.items():
        if tag=='sparc_m_l_0p5':
            for height in (.2,.65):
                v,_ = solve(cfg,stars,gas,ml,r,1024,height)
                control = [x for x in old if float(x['height'])==height and x['anchor']==tag]
                expected = [[float(x[k]) for x in control] for k in ('baryon_kms','qumond_kms')]
                np.testing.assert_allclose(v,expected,rtol=1e-9)
        changes = []
        for mesh in (512,1024):
            fixed,a = solve(cfg,stars,gas,ml,r,mesh,avg)
            flared,b = solve(cfg,stars,gas,ml,r,mesh,None)
            assert a[:2]==b[:2] and abs(a[2]-b[2])<.002
            for i,u in enumerate(r):
                forces.append([tag,mesh,ml,u,avg,flare(u),*fixed[:,i],*flared[:,i]])
            delta = flared-fixed
            changes.append(delta)
            for i,law in enumerate(('baryon','qumond')):
                x = delta[i,2:9]
                effects.append([tag,mesh,law,*b,avg,x.min(),x.max(),np.sqrt(np.mean(x*x))])
        for i,law in enumerate(('baryon','qumond')):
            x,y = [d[i,2:9] for d in changes]
            summary.append([tag,law,np.sqrt(np.mean(y*y)),max(abs(y)),max(abs(y-x)),
                            np.sqrt(np.mean((y-x)**2)),np.count_nonzero(x*y>0)])
    assert len(forces)==72 and len(summary)==6
    write('forces','anchor mesh ml radius_kpc mean_kpc local_kpc B_fixed Q_fixed B_flare Q_flare',forces)
    write('effects','anchor mesh field stars_msun gas_msun grid_height_kpc column_error mean_kpc min_kms max_kms rms_kms',effects)
    write('summary','anchor field rms_kms peak_kms mesh_peak_kms mesh_rms_kms same_sign',summary)


if __name__=='__main__':
    main()
