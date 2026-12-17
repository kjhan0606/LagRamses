"""Measure the native live-gas response with common radial bins in DDO 154."""
import csv
import json
from pathlib import Path

import numpy as np
from scipy.ndimage import map_coordinates

from analyze_qumond_spherical_reference import (read_uniform_gravity_fields,
                                                  periodic_poisson,fourth_order_force)
from ddo154_live_qumond_seed import (read_grafic,stellar_density,UNIT_L,UNIT_T,
                                      UNIT_V,KPC_CM,RHO_UNIT,BOX_KPC,verify)


def inward_samples(force,radii,n):
    angles=2.*np.pi*np.arange(64)/64.
    r=radii/BOX_KPC*n
    x,y=np.cos(angles),np.sin(angles)
    centre=(n-1)/2.
    ix=centre+r[:,None]*x
    iy=centre+r[:,None]*y
    iz=np.full_like(ix,centre)
    return -np.median(map_coordinates(force[0],[ix,iy,iz],order=1)*x
                      +map_coordinates(force[1],[ix,iy,iz],order=1)*y,axis=1)


def main():
    snapshot=Path("output_00001/data_00001.h5")
    verify(snapshot)
    seed=json.loads(Path("seed.json").read_text())
    check=json.loads(Path("verified.json").read_text())
    if not 20.<=check["time_myr"]<=21.:
        raise RuntimeError("Native run did not reach the registered physical endpoint")
    n=seed["mesh"]
    gas,_,_,_=read_uniform_gravity_fields(snapshot,tuple(f"uold_{i}" for i in range(1,6)),group="hydro")
    force,_,_,_=read_uniform_gravity_fields(snapshot,("f_1","f_2","f_3"))
    initial=[read_grafic(Path("ic")/f"ic_{f}",n) for f in ("d","u","v","w")]
    x=(np.arange(n)+.5)*BOX_KPC/n-BOX_KPC/2.
    xx,yy=np.meshgrid(x,x,indexing="ij")
    R=np.hypot(xx,yy)
    azimuth_rotation=lambda vx,vy: (-vx*yy[:,:,None]+vy*xx[:,:,None])/R[:,:,None]
    radial_motion=lambda vx,vy: (vx*xx[:,:,None]+vy*yy[:,:,None])/R[:,:,None]
    radius=np.loadtxt("iorio.txt",usecols=0)*4.04*1000.*np.pi/648000.
    bar=fourth_order_force(periodic_poisson(gas[0]+stellar_density(n,seed),1./n),1./n)
    gbar=inward_samples(bar,radius,n)*UNIT_L/UNIT_T**2
    total=inward_samples(force,radius,n)*UNIT_L/UNIT_T**2
    dx=BOX_KPC/n
    states=[]
    for name,rho,vx,vy in (("initial",initial[0],initial[1],initial[2]),
                           ("final",gas[0],gas[1]/gas[0],gas[2]/gas[0])):
        states.append((name,rho,azimuth_rotation(vx,vy)*UNIT_V,radial_motion(vx,vy)*UNIT_V))
    rows=[]
    for i,r in enumerate(radius):
        mask=abs(R-r)<.5*dx
        if not mask.any():
            raise ValueError("No gas cells in a registered annulus")
        values={}
        for name,rho,rotation,radial in states:
            weight=rho[mask]
            norm=weight.sum()
            z=np.broadcast_to(abs(x),weight.shape)
            vphi=rotation[mask]
            vr=radial[mask]
            mean_phi=float(np.sum(weight*vphi)/norm)
            mean_radial=float(np.sum(weight*vr)/norm)
            values.update({f"{name}_mass_msun":float(norm*RHO_UNIT*dx**3),
                           f"{name}_mean_abs_z_kpc":float(np.sum(weight*z)/norm),
                           f"{name}_vphi_kms":mean_phi,
                           f"{name}_vr_kms":mean_radial})
        rows.append(dict(radius_kpc=float(r),gbar_cgs=float(gbar[i]),gtotal_cgs=float(total[i]),**values))
    with Path("disc_response.csv").open("x",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__=="__main__":
    main()
