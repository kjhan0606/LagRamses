"""Recover the halo acceleration implied by the NGC 5105 QUMOND field."""
from scipy.optimize import brentq, nnls
from ngc2403_external_halo import G, H, DARK_FRACTION, forward_stellar_mass, halo_structure, nfw_f
from pathlib import Path
import numpy as np
from rar_outer_speed import (geometries, deposit, gravity, angles, conversion, dm_v2,
                             halo_parameters, read, write)
from matplotlib import pyplot as plt

samples = read(Path("sensitivity.csv"))
galaxy,frame,D,sm,hm,r,phase,pairs,window,sx,hx,angular = next(
    t for t in geometries(intermediate=True) if t[0]=="NGC5105" and t[1]=="HI")
order = np.argsort(np.ravel(pairs))
arc = np.ravel(pairs)[order]
np.testing.assert_array_equal(arc,np.arange(40,69,4))
kernel = np.stack([w for pair in window for w,_ in pair])[order]
response = kernel@np.array([np.interp(phase,np.r_[0.,angles],np.r_[0.,v]) for v in np.eye(len(angles))]).T

original = read(Path("interior.csv"))
ends = np.searchsorted(angles,arc[[0,-1]])
idx = np.searchsorted(angles,arc)
fields, residuals, summary = [], [], []
store = {"response":response,"angles":angles,"arc":arc}
for case,(distance,ml,gas) in enumerate([(47.2,.5,1.),(56.7,.7,.8)]):
    d = distance/D
    rad = r*d
    masses = sm*d**2*ml/.5,hm*d**2*gas
    for n in (256,512):
        box = 128.*d
        planes = [deposit(xy*angular*d,m,n,box) for xy,m in zip((sx,hx),masses)]
        bar,q = gravity(n,box,planes,rad)
        assert np.all(bar>0) and np.all(q>0)
        vb2,vq2 = [g*rad/conversion for g in (bar,q)]
        target = response@np.sqrt(vq2)
        ref = [t for t in original if float(t["D"])==distance and int(t["n"])==n and t["variant"]=="shared"]
        np.testing.assert_array_equal(arc,[int(t["arc"]) for t in ref])
        np.testing.assert_allclose(target,[float(t["Q"]) for t in ref],atol=1.e-8,rtol=0)
        if n==512:
            store.update({f"{key}{case}":v for key,v in dict(radius=rad,vb2=vb2,vq2=vq2,
                         mstar=masses[0].sum(),target=target,D=distance,ml=ml,gas=gas).items()})
        excess = vq2-vb2
        mass = excess*rad/G
        # Positive linear combinations of nested uniform spheres give decreasing shell densities.
        basis = np.minimum((rad[:,None]/rad[None,:])**3,1.)
        design = G*1.e10*basis/rad[:,None]
        w,norm = nnls(design/1.e4,excess/1.e4,maxiter=10000)
        fitted = basis@(1.e10*w)
        rho = np.diff(np.r_[0.,fitted])/np.diff(np.r_[0.,4*np.pi*rad**3/3])
        assert rho.min()>=-1.e-7 and np.diff(rho).max()<=1.e-5
        models = {"shell":design@w}
        r1,r2 = rad[ends]
        m1,m2 = mass[ends]
        assert m1>0 and m2>0
        # Both enclosed masses fix the NFW scale radius and its amplitude.
        ratio = m2/m1
        tag = dict(n=n,D=distance,ml=ml,gas=gas)
        ans = dict(**tag,r1=r1,r2=r2,m1=m1,m2=m2,ratio=ratio,limit=(r2/r1)**2,
                   rs=None,c200=None,m200=None,ds=None,dc=None)
        if 1.<ratio<(r2/r1)**2:
            rs = np.exp(brentq(lambda t:nfw_f(r2/np.exp(t))/nfw_f(r1/np.exp(t))-ratio,-9.,12.))
            amplitude = m1/nfw_f(r1/rs)
            c = np.exp(brentq(lambda t:np.log(DARK_FRACTION*100*H**2/G*(np.exp(t)*rs)**3/
                                              nfw_f(np.exp(t))/amplitude),-15.,10.))
            m200 = 100*H**2/G*(c*rs)**3
            dc = np.log10(c/halo_structure(m200,0.)[1])
            ds = np.log10(masses[0].sum()/forward_stellar_mass(m200))
            ans.update(rs=rs,c200=c,m200=m200,ds=ds,dc=dc)
            models["endpoint_nfw"] = dm_v2(rad,m200,c*rs,c)
            np.testing.assert_allclose(models["endpoint_nfw"][ends],excess[ends],rtol=1.e-8)
        summary.append(ans)
        for j,a in enumerate(angles):
            fields.append(dict(**tag,arc=a,kpc=rad[j],bar=bar[j],Q=q[j],excess=q[j]-bar[j],
                               required_mass=mass[j],sphere_mass=fitted[j],shell_density=rho[j],weight=w[j]*1.e10))
        for label,component in models.items():
            v = np.sqrt(vb2+component)
            delta = target-response@v
            raw = np.sqrt(vq2[idx])-v[idx]
            for a,pre,post in zip(arc,raw,delta):
                residuals.append(dict(**tag,model=label,arc=a,intrinsic=pre,beam=post))
            print(n,distance,label,"maximum absolute km/s",np.abs(raw).max(),np.abs(delta).max(),flush=True)
np.savez_compressed("target.npz",**store)
write("required",fields)
write("residuals",residuals)
write("inferred",summary)
print("NGC5105_TARGET_VERIFIED")
