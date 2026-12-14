"""Periodic fourth-order gradient projection of the DDO 52 local excess field."""
import csv
from itertools import product

import numpy as np

from ddo52_fixed_field import (A0_CGS, AZIMUTH_SELECTIONS, PRIMARY, REDUCTIONS, UNITS_TIME_S,
                               azimuthal_medians, contrast, density_reference, discrete_reference,
                               disc_plane_force_components, sha256, write_csv)
from ddo52_vector_grid import BASE
from ddo52_vector_response import local_projection


def project(excess):
    """Orthogonal projector onto the range of the actual centred fourth-order gradient."""
    n = excess.shape[-1]
    if n%2 or excess.shape != (3,n,n,n) or not np.isfinite(excess).all():
        raise ValueError("Expected a finite even cubic vector field")
    q = 2*np.pi*np.fft.fftfreq(n)
    g = np.sin(q)*(4-np.cos(q))/3
    g[[0,n//2]] = 0.
    axes = (g[:,None,None],g[None,:,None],g[None,None,:n//2+1])
    norm2 = sum(axis**2 for axis in axes)
    null = list(product((0,n//2),repeat=3))
    parity = np.zeros((3,2,2,2))
    indices = np.indices((2,2,2))
    potential = np.zeros_like(norm2,dtype=complex)
    mean = np.zeros(3)
    for i,axis in enumerate(axes):
        modes = np.fft.rfftn(excess[i])
        mean[i] = modes[0,0,0].real/n**3
        for mode in null[1:]:
            parity[i] += modes[mode].real/n**3 * (-1.)**sum(j//(n//2)*r for j,r in zip(mode,indices))
        potential += modes*axis
    del modes
    np.divide(potential,norm2,out=potential,where=norm2>0)
    projected = np.empty_like(excess,dtype=float)
    for i,axis in enumerate(axes):
        projected[i] = np.fft.irfftn(potential*axis,s=(n,n,n),axes=(0,1,2))
    return projected,mean,parity


def split(newton,qumond,a0,geometry,radii):
    factor = geometry["unit_length_cm"]/(100*UNITS_TIME_S**2)
    def samples(force):
        return tuple(v*factor for v in disc_plane_force_components(force,radii,geometry,nphi=64))

    radial,tangent = samples(newton)
    curves = dict(local=local_projection(radial,tangent),field=samples(qumond)[0])
    del qumond
    x = np.maximum(np.sqrt(np.sum(newton**2,axis=0))/a0,1.e-30)
    excess = newton*(.5*(np.sqrt(1+4/x)-1))
    del x
    projected,mean,parity = project(excess)
    # Interpolate each excess separately. Projection and sampling are linear.
    curves["grid_local"] = radial + samples(excess)[0]
    excess -= mean[:,None,None,None]
    curves["no_mean"] = radial + samples(excess)[0]
    for i,j,k in product(range(2),repeat=3):
        excess[:,i::2,j::2,k::2] -= parity[:,i,j,k,None,None,None]
    curves["resolved"] = radial + samples(excess)[0]
    curves["projected"] = radial + samples(projected)[0]
    medians = {key:azimuthal_medians(a) for key,a in curves.items()}
    for i,name in enumerate(AZIMUTH_SELECTIONS):
        c = {k:contrast(np.array(PRIMARY),a[i]) for k,a in medians.items()}
        if any(v is None or not np.isfinite(v) for v in c.values()):
            raise ValueError("Undefined log contrast")
        changes = dict(interpolation=c["grid_local"]-c["local"], mean=-c["grid_local"]+c["no_mean"],
                       nyquist=c["resolved"]-c["no_mean"], projection=c["projected"]-c["resolved"],
                       operator=c["field"]-c["projected"])
        yield dict(selection=name,**{k+"_dex":v for k,v in c.items()},
                   **{k+"_shift_dex":v for k,v in changes.items()},gap_dex=c["field"]-c["local"],
                   mean_norm_m_s2=factor*np.linalg.norm(mean),
                   nyquist_rms_m_s2=factor*np.linalg.norm(parity)/np.sqrt(8))


def run(output,inputs,mass_map):
    if sha256(BASE) != "279d2f57800402017052548078f0099c4b1aa35f6bb0cde15c158ea9008bb0f4":
        raise ValueError("Unexpected vector reference")
    with BASE.open() as stream:
        baseline = {(r["weighting"],r["selection"]):r for r in csv.DictReader(stream)}
    metadata,source,_,angles,radii,primary = inputs
    np.testing.assert_array_equal(angles[primary],PRIMARY)
    rows = []
    for weighting in REDUCTIONS:
        path,stars,gas = mass_map(metadata,weighting)
        for mesh,scale in ((128,1),(256,1),(512,1),(512,2)):
            geometry = dict(source,unit_length_cm=source["unit_length_cm"]*scale)
            a0 = A0_CGS*UNITS_TIME_S**2/geometry["unit_length_cm"]
            density = density_reference(path,source,mesh,[stars,gas],box_scale=scale)
            newton,qumond = discrete_reference(density,1/mesh,a0)
            del density
            for row in split(newton,qumond,a0,geometry,radii[primary]):
                if mesh==256:
                    ref = baseline[weighting,row["selection"]]
                    for k,key in (("local_dex","vector_dex"),("field_dex","field_dex")):
                        np.testing.assert_allclose(row[k],float(ref[key]),atol=1.e-11,rtol=0)
                rows.append(dict(weighting=weighting,mesh=mesh,box_kpc=source["box_kpc"]*scale,**row))
            del newton,qumond
    write_csv(output/"projection.csv",rows)
