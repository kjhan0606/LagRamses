"""Compare input and output gradient projections of the periodic DDO 52 excess."""
import csv
from itertools import product

import numpy as np

from ddo52_fixed_field import (A0_CGS, AZIMUTH_SELECTIONS, PRIMARY, REDUCTIONS, UNITS_TIME_S,
                               azimuthal_medians, contrast, density_reference, discrete_reference,
                               disc_plane_force_components, sha256, write_csv)
from ddo154_fixed_field import KPC_CM
from ddo52_vector_grid import BASE
from ddo52_vector_response import local_projection
from rar_zoom_field_split import project_in_place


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
    del projected
    # The divergence sees the second-order longitudinal component. Reuse
    # the filtered cube only after sampling all unprojected stages.
    project_in_place(excess,1./newton.shape[1])
    curves["centred"] = radial + samples(excess)[0]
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
                   projection2_dex=c["centred"]-c["resolved"],
                   operator2_dex=c["field"]-c["centred"],
                   p4_minus_p2_dex=c["projected"]-c["centred"],
                   mean_norm_m_s2=factor*np.linalg.norm(mean),
                   nyquist_rms_m_s2=factor*np.linalg.norm(parity)/np.sqrt(8))


GRIDS = ((128,1),(256,1),(512,1),(512,2))


def sphere_density(mesh, radius, a0):
    """Compensated density contrast, in code units for a unit periodic box."""
    if not 0 < radius < .5 or not 0 < a0 < np.inf or mesh < 8 or mesh%2:
        raise ValueError("Require a compact sphere inside an even periodic grid")
    axis2 = (((np.arange(mesh)+.5)/mesh-.5)/radius)**2
    # g_N/a0 = u (1-u^2)^6 inside u=r/R<1. Fill slabs to limit memory.
    rho = np.empty((mesh,)*3)
    for i,u2 in enumerate(axis2):
        t = u2 + axis2[:,None] + axis2[None,:]
        rho[i] = (a0/(4*np.pi*radius)) * np.maximum(1-t,0.)**5 * (3-15*t)
    return rho


def sphere_rows(mesh, box_kpc, radii, radius_kpc=16.):
    """Compare the numerical fields with the continuum solution at fixed physical radii."""
    u = np.asarray(radii)/radius_kpc
    if u.shape != (3,) or not np.all((u>0)&(u<1)) or not np.all(np.diff(u)>0):
        raise ValueError("Need three increasing interior radii")
    if not np.allclose(u/u[0],np.array(PRIMARY)/PRIMARY[0],atol=0,rtol=1.e-12):
        raise ValueError("Radii must have the same ratios as the DDO 52 triplet")
    geometry = dict(unit_length_cm=box_kpc*KPC_CM)
    factor = geometry["unit_length_cm"]/(100*UNITS_TIME_S**2)
    a0 = A0_CGS/(100*factor)
    rho = sphere_density(mesh,radius_kpc/box_kpc,a0)
    mass_imbalance = abs(rho.sum())/np.abs(rho).sum()
    newton,qumond = discrete_reference(rho,1/mesh,a0)
    del rho
    gn = (A0_CGS/100)*u*(1-u*u)**6
    gq = gn/2 + np.sqrt(gn**2/4 + gn*A0_CGS/100)
    exact = contrast(np.asarray(radii),gq)
    errors = {}
    for name,force,truth in (("newton",newton,gn),("field",qumond,gq)):
        radial,tangent = disc_plane_force_components(force,radii,geometry,nphi=64)
        errors[name+"_max_radial_relative"] = np.max(abs(radial*factor/truth[:,None]-1))
        errors[name+"_max_tangent_relative"] = np.max(abs(tangent*factor/truth[:,None]))
    for row in split(newton,qumond,a0,geometry,radii):
        yield dict(mesh=mesh,box_kpc=box_kpc,radius_kpc=radius_kpc,mass_imbalance=mass_imbalance,
                   exact_dex=exact,field_error_dex=row["field_dex"]-exact,
                   projected_error_dex=row["projected_dex"]-exact,
                   centred_error_dex=row["centred_dex"]-exact,**errors,**row)


SHIFTS = ("interpolation", "mean", "nyquist", "projection", "operator")
MAIN_SHIFTS = tuple(k+"_shift_dex" for k in SHIFTS)
METRICS = ("gap_dex",) + MAIN_SHIFTS + ("projection2_dex","operator2_dex","p4_minus_p2_dex")


def sector_margins(rows):
    """Sharp per-ring log-ratio perturbation radii for sector signs and ordering."""
    pairs = {}
    for row in rows:
        if row["selection"] == "full_ring":
            continue
        key = row["weighting"],row["mesh"],row["box_kpc"]
        pair = pairs.setdefault(key,{})
        side = row["selection"]
        if side in pair or side not in AZIMUTH_SELECTIONS[1:] or not np.isfinite(row["gap_dex"]):
            raise ValueError("Invalid sector gap")
        pair[side] = row["gap_dex"]
    for (weighting,mesh,box),pair in sorted(pairs.items()):
        if len(pair)!=2:
            raise ValueError("Missing opposite sector")
        pos,neg = pair["positive_major_axis"],pair["negative_major_axis"]
        # Middle weight +1, endpoint weights negative and summing to -1.
        # Opposite perturbations on the two sides attain the ordering bound.
        yield dict(weighting=weighting,mesh=mesh,box_kpc=box,
                   positive_dex=pos,negative_dex=neg,positive_minus_negative_dex=pos-neg,
                   opposite_signs=bool(min(pos,neg)<0<max(pos,neg)),
                   sign_radius_dex=min(abs(pos),abs(neg))/2,order_radius_dex=abs(neg-pos)/4)


def stability(rows, controls):
    """Pair meshes at fixed box and boxes at fixed pitch before comparing the two map reductions."""
    grids = [(n,64*scale) for n,scale in GRIDS]

    def index(records, maps):
        table = {}
        for row in records:
            key = (row.get("weighting"),row["selection"],(row["mesh"],row["box_kpc"]))
            if key in table:
                raise ValueError("Repeated projection case")
            if not np.isfinite([row[k] for k in METRICS]).all():
                raise ValueError("Nonfinite projection term")
            np.testing.assert_allclose(sum(row[k] for k in MAIN_SHIFTS),row["gap_dex"],rtol=0,atol=1.e-12)
            np.testing.assert_allclose([row["projection_shift_dex"]-row["projection2_dex"],
                                        row["operator2_dex"]-row["operator_shift_dex"]],
                                       row["p4_minus_p2_dex"],rtol=0,atol=1.e-12)
            table[key] = row
        if set(table) != set(product(maps,AZIMUTH_SELECTIONS,grids)):
            raise ValueError("Incomplete or unexpected projection cases")
        return table

    disc = index(rows,REDUCTIONS)
    sphere = index(controls,[None])
    positive,negative = "positive_major_axis","negative_major_axis"

    def sequence(table,weighting,selection,key):
        if selection == "positive_minus_negative":
            return sequence(table,weighting,positive,key)-sequence(table,weighting,negative,key)
        return np.array([table[weighting,selection,grid][key] for grid in grids])

    for selection in (*AZIMUTH_SELECTIONS,"positive_minus_negative"):
        for key in METRICS:
            control = sequence(sphere,None,selection,key)
            values = {m:sequence(disc,m,selection,key) for m in REDUCTIONS}
            pooled = np.stack(list(values.values()))
            for weighting,v in values.items():
                coarse,base,fine,wide = v
                yield dict(weighting=weighting,selection=selection,metric=key,
                           coarse_dex=coarse,base_dex=base,fine_dex=fine,wide_dex=wide,
                           coarse_to_base_dex=base-coarse,base_to_fine_dex=fine-base,
                           base_to_wide_dex=wide-base,
                           smaller_fine_step=abs(fine-base)<abs(base-coarse),
                           same_sign=bool(v.min()>0 or v.max()<0),
                           same_sign_both_maps=bool(pooled.min()>0 or pooled.max()<0),
                           sphere_coarse_dex=control[0],sphere_base_dex=control[1],
                           sphere_fine_dex=control[2],sphere_wide_dex=control[3])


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
        for mesh,scale in GRIDS:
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
    controls = [row for mesh,scale in GRIDS
                for row in sphere_rows(mesh,source["box_kpc"]*scale,radii[primary])]
    write_csv(output/"projection_sphere.csv",controls)
    write_csv(output/"projection_stability.csv",list(stability(rows,controls)))
    write_csv(output/"projection_margins.csv",list(sector_margins(rows)))
