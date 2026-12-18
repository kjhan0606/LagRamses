"""Linear baryon density and velocity variance on fixed baryonic mass scales."""
import csv
import sys
import json
from configparser import ConfigParser
from pathlib import Path
import numpy as np
from scipy.special import spherical_jn
from scipy.integrate import trapezoid
from peak_parent_volume import shells
from qumond_parent_spectra import spline
from ramses_snapshot_units import CRITICAL_DENSITY_H1

weighted=sys.argv[1:]==['--weighted-l14']
assert weighted or not sys.argv[1:]
level=14 if weighted else 13
norm=json.loads(Path('music/normalization.json').read_text())
tables=[]
for model in 'ql':
    root=Path('zoom',model)
    cfg=ConfigParser()
    cfg.read(root/'work/music.conf')
    assert cfg.getint('setup','boxlength')==100 and cfg.getint('setup','zstart')==99
    assert cfg.getint('setup','levelmax')==level and cfg.getfloat('setup','force_pnorm')==norm['force_pnorm']
    assert cfg.getfloat('cosmology','nspec')==norm['nspec']
    assert cfg.getfloat('cosmology','Omega_b')==norm['omega_b']
    np.testing.assert_allclose(cfg.getfloat('cosmology','H0'),100*norm['h'],rtol=1e-12)
    table=np.loadtxt(root/'transfer_z99.dat')
    np.testing.assert_array_equal(table,np.loadtxt(Path('music',model,'transfer_z99.dat')))
    tables.append(table)

box=100.
dk=2*np.pi/box
limit=np.pi*2**level/box
k,mult=shells(box)
assert len(k)==len(mult) and mult[0]==6
A=norm['force_pnorm']
ns=norm['nspec']
velocity=[norm['velocity_factor_km_s_per_Mpc_h'],norm['lcdm_velocity_factor']]


def spectrum(wave):
    # Rows are the two variances and their signed covariance before smoothing.
    def pair(col,scale,power):
        a,b=[s*spline(t,col,wave) for s,t in zip(scale,tables)]
        return A*wave**power*np.stack([a*a,b*b,a*b])
    return np.stack([pair(2,[1,1],ns),pair(11,velocity,ns-2)])


def windows(wave,R):
    x=wave*R
    if weighted:
        # Fourier transform of normalized (1-r^2/R^2)^3 on r<R.
        def profile(u):
            return np.where(u<0.05, 1-u**2/22+u**4/1144-u**6/102960,
                            945*spherical_jn(4,u)/u**4)
        small=profile(x)
        big=profile(2*x)
        return np.stack([small,small-big])**2
    small=3*spherical_jn(1,x)/x
    big=3*spherical_jn(1,2*x)/(2*x)
    return np.stack([small,small-big])**2


def continuum(lo):
    lk=np.linspace(np.log(lo),np.log(limit),131073)
    wave=np.exp(lk)
    power=spectrum(wave)*(4*np.pi*wave**3)
    def integrate(R):
        y=power[:,None,:,:]*windows(wave,R)[None,:,None,:]
        a=trapezoid(y,lk,axis=-1)
        b=trapezoid(y[...,::2],lk[::2],axis=-1)
        return a,b
    return integrate


def periodic(max_shell):
    use=k<=max_shell*dk*(1+1e-12)
    wave=k[use]
    power=spectrum(wave)*mult[use]*dk**3
    tail=continuum(dk*np.sqrt(max_shell**2+.5))
    def evaluate(R):
        discrete=np.einsum('fsk,wk->fws',power,windows(wave,R))
        a,b=tail(R)
        return a+discrete,b+discrete
    return evaluate


def scaled_error(a,b):
    denom=a.copy()
    denom[:,:,2]=np.sqrt(a[:,:,0]*a[:,:,1])
    return (abs(a-b)/denom).max()


full=continuum(1.1e-5)
primary=periodic(192)
alternate=periodic(96)
rows=[]
masses=(1e8,1e9,1e10,1e11,1e12)
if weighted:
    # Label the geometric sphere by its unweighted mean baryonic mass.
    masses=(4*np.pi/3*CRITICAL_DENSITY_H1*norm['omega_b']/norm['h']*(8*box/2**level)**3,)
    from scipy.integrate import quad as integrate
    for u in (.001,.04,.05,.1,1.,5.,20.):
        expected=integrate(lambda r:r*r*(1-r*r)**3*np.sinc(u*r/np.pi),0,1)[0]*315/16
        np.testing.assert_allclose(windows(np.array([u]),1)[0,0],expected**2,atol=1e-14)
for mass in masses:
    R=(3*mass*norm['h']/(4*np.pi*CRITICAL_DENSITY_H1*norm['omega_b']))**(1/3)
    a,b=full(R)
    c,d=primary(R)
    e,_=alternate(R)
    quad=max(scaled_error(a,b),scaled_error(c,d))
    sensitivity=scaled_error(c,e)
    assert quad<1e-5 and sensitivity<.005
    for i,field in enumerate(['density','velocity']):
        for j,window in enumerate((['weighted','nested'] if weighted else ['sphere','difference'])):
            q,l,cross=c[i,j]
            assert q>0 and l>0 and abs(cross)<=np.sqrt(q*l)
            rows.append([mass,R,field,window,np.sqrt(q),np.sqrt(l),np.sqrt(q/l),cross/np.sqrt(q*l),
                         np.sqrt(a[i,j,0]/a[i,j,1]),np.sqrt(q/a[i,j,0]),np.sqrt(l/a[i,j,1]),quad,sensitivity])
with open('mass.csv','x') as out:
    writer=csv.writer(out)
    writer.writerow('mass_msun R_Mpc_h field window rms_q rms_l ratio_q_l correlation continuum_ratio box_factor_q box_factor_l quad_change tail_change'.split())
    writer.writerows(rows)
