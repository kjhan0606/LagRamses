"""QUMOND external-field sensitivity on the velocity-blind radial sources."""
import argparse
import csv
from pathlib import Path

import numpy as np
from scipy.ndimage import map_coordinates

from analyze_qumond_spherical_reference import (discrete_phantom_density,
                                                 fourth_order_force, periodic_poisson)
from rar_paper2_wallaby_force import A0, G_SIGMA, PRIORS, read, surface_profiles


def ring_vectors(field, radii, dx):
    angles = (np.arange(64)+.5)*2*np.pi/64
    direction = np.stack((np.cos(angles),np.sin(angles),np.zeros_like(angles)))
    transverse = np.stack((-np.sin(angles),np.cos(angles),np.zeros_like(angles)))
    coordinates = (field.shape[1]-1)/2 + radii[:,None,None]/dx*direction[None,:,:]
    samples = np.array([map_coordinates(component,coordinates.transpose(1,0,2),order=1,mode='grid-wrap')
                        for component in field])
    radial = -np.sum(samples*direction[:,None,:],axis=0)*G_SIGMA*.01
    tangent = np.sum(samples*transverse[:,None,:],axis=0)*G_SIGMA*.01
    vertical = samples[2]*G_SIGMA*.01
    return radial,tangent,vertical


def solve(source, stellar, hydrogen, prior, n, dx, external_fields, baseline, *, signed=False, axes=None):
    coordinates=(np.arange(n)+.5-n/2)*dx
    radius=np.hypot(coordinates[:,None], coordinates[None,:])
    star,gas=surface_profiles(stellar,hydrogen,source,prior,radius,1.,n*dx/2)
    height=.1
    vertical=np.exp(-(np.abs(coordinates)-dx/2)/height)*(-np.expm1(-dx/height))/(2*dx)
    density=(star+gas)[:,:,None]*vertical[None,None,:]
    del radius,star,gas
    newtonian=fourth_order_force(periodic_poisson(density,dx),dx)
    rings=np.arange(int(source['full_stellar_annuli']))+.5
    baryons=ring_vectors(newtonian,rings,dx)[0].mean(axis=1)
    if n==256 and dx==.125:
        expected=np.array([float(baseline[(source['name'],prior,r)]['g_baryon_m_s2']) for r in rings])
        np.testing.assert_allclose(baryons,expected,rtol=.03,atol=0.)
    output=[]
    mass=density.sum()
    for strength,orientation in external_fields:
        if axes is None:
            axis = np.array([1.,0.,0.]) if orientation=='in_plane' else np.array([0.,0.,1.])
        else:
            axis = np.asarray(axes[orientation], dtype=float)
            assert axis.shape == (3,)
            np.testing.assert_allclose(np.linalg.norm(axis),1.,rtol=1.e-12)
        efield=axis*A0*strength
        phantom=discrete_phantom_density(newtonian,dx,A0,efield)
        qumond=fourth_order_force(periodic_poisson(density+phantom,dx),dx)
        del phantom
        # A numerical internal bulk force would spuriously enter the
        # freely falling frame. Measure it directly and report it.
        bulk=np.array([np.sum(component*density)/mass for component in qumond])
        qumond-=bulk[:,None,None,None]
        rad,tan,vert=ring_vectors(qumond,rings,dx)
        del qumond
        for j,r in enumerate(rings):
            if not np.isfinite([rad[j],tan[j],vert[j]]).all() or (not signed and rad[j].mean()<=0):
                raise ValueError('Invalid mean inward ring acceleration')
            output.append(dict(name=source['name'],prior=prior,nmesh=n,full_box_beams=n*dx,cell_beams=dx,
                external_newton_a0=strength,orientation=orientation,radius_beams=r,
                radius_arcsec=r*float(source['beam_major_arcsec']),g_baryon_m_s2=baryons[j],
                g_qumond_mean_m_s2=rad[j].mean(),g_qumond_median_m_s2=np.median(rad[j]),
                radial_azimuthal_rms_m_s2=np.std(rad[j]),tangent_rms_m_s2=np.sqrt(np.mean(tan[j]**2)),
                vertical_rms_m_s2=np.sqrt(np.mean(vert[j]**2)),bulk_force_m_s2=np.linalg.norm(bulk)*G_SIGMA*.01))
        print(source['name'],prior,n,dx,strength,orientation,flush=True)
    return output


def main(candidates,stellar,hydrogen,accelerations,signed=False):
    sources,stellar,hydrogen,accelerations=map(read,(candidates,stellar,hydrogen,accelerations))
    baseline={(r['name'],r['prior'],float(r['radius_beams'])):r for r in accelerations
              if r['full_nmesh']=='256' and float(r['star_height_beams'])==.1}
    fields=[(0.,'normal')]+[(s,o) for s in (.003,.03,.1) for o in ('normal','in_plane')]
    rows=[]
    for source in sources:
        for prior in PRIORS:
            rows.extend(solve(source,stellar,hydrogen,prior,256,.125,fields,baseline,signed=signed))
        # Two resolution and box checks in different group environments.
        if source['name'] in ('WALLABY J103523-281855','WALLABY J123636+063715'):
            for dx in (.0625,.125):
                rows.extend(solve(source,stellar,hydrogen,PRIORS[0],512,dx,[(.03,'in_plane')],baseline))
    with Path('efe_rings.csv').open('x',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]),lineterminator='\n');writer.writeheader();writer.writerows(rows)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ('candidates','stellar','hydrogen','accelerations'):
        parser.add_argument(name,type=Path)
    parser.add_argument("--signed",action="store_true",help="Allow outward mean forces for signed diagnostics")
    main(**vars(parser.parse_args()))
