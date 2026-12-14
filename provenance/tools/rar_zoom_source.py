"""Conservative fixed-source cutout from a periodic lagRamses hydro snapshot."""
import argparse
import json
from pathlib import Path

import h5py
import numpy as np
from scipy.ndimage import map_coordinates

from analyze_qumond_spherical_reference import (A0_CGS, G_CGS, discrete_reference,
                                                fourth_order_force, periodic_poisson)
from lcdm_g205_spatial_refinement_z49 import grid_parent_coordinates
from ramses_snapshot_units import M_PER_KPC, MSUN_G, physical_units

CHUNK = 65536
CHILD = (np.arange(8)[:,None] >> np.arange(3)) & 1


def gas_grid(h, start, level, n):
    """Deposit gas mass in code units and check the leaf volume per target cell."""
    attrs = h["header"].attrs
    first,last = (int(np.asarray(attrs[k]).item()) for k in ("levelmin","nlevelmax"))
    if not 1<=first<=last<=22 or level<first:
        raise ValueError("Unsupported AMR level range")
    mass = np.zeros((n,n,n))
    coverage = np.zeros_like(mass)
    for lev in range(first,last+1):
        if f"amr/level_{lev}" not in h:
            continue
        amr = h[f"amr/level_{lev}"]
        grids = len(amr["xg_1"])
        if not grids:
            continue
        rho = h[f"hydro/level_{lev}/uold_1"]
        flags = amr["son_flag"]
        if rho.shape!=flags.shape or flags.shape!=(8*grids,):
            raise ValueError("Inconsistent gas and AMR fields")
        # Integer coordinates at the finer of the two levels.
        leaf,cell = 2**max(0,level-lev),2**max(0,lev-level)
        box = 2**max(level,lev)
        for i in range(0,grids,CHUNK):
            sl = slice(i,i+CHUNK)
            x = np.column_stack([amr[f"xg_{d}"][sl] for d in (1,2,3)])
            parent = grid_parent_coordinates(x,lev)
            delta = (2*parent*leaf-start*cell+2*leaf)%box-2*leaf
            # Include parents straddling a cutout edge or the periodic seam.
            near = ((delta<n*cell)&(delta+2*leaf>0)).all(axis=1)
            if n*cell+2*leaf>=box:
                near[:] = True
            if not near.any():
                continue
            block = slice(8*i,8*(i+CHUNK))
            son = flags[block].reshape(-1,8)[near]
            if not np.isin(son,(0,1)).all():
                raise ValueError("Unexpected child flag")
            j,k = np.nonzero(son==0)
            xyz = (2*parent[near][j]+CHILD[k])*leaf
            density = rho[block].reshape(-1,8)[near][j,k].astype(float)
            if not np.isfinite(density).all() or np.any(density<0):
                raise ValueError("Invalid leaf gas density")
            if leaf==1:
                index = ((xyz-start*cell)%box)//cell
                keep = (index<n).all(axis=1)
                idx = tuple(index[keep].T)
                np.add.at(mass,idx,density[keep]*2.**(-3*lev))
                np.add.at(coverage,idx,1./cell**3)
            else:
                # Coarser leaves are piecewise constant. Clip periodic copies.
                offset = (xyz-start)%box
                for shift in CHILD*box:
                    lo = offset-shift
                    use = ((lo<n)&(lo+leaf>0)).all(axis=1)
                    for corner,d in zip(lo[use],density[use]):
                        cube = tuple(slice(max(0,v),min(n,v+leaf)) for v in corner)
                        mass[cube] += d*2.**(-3*level)
                        coverage[cube] += 1.
    if not np.all(coverage==1):
        raise ValueError("Incomplete or overlapping gas coverage")
    return mass


def deposit(grid, xyz, mass, start, level):
    """Select by centre, then use periodic cell-centred CIC in the cutout."""
    if (not np.isfinite(mass).all() or np.any(mass<0) or xyz.shape!=(len(mass),3)
            or not np.all((xyz>=0)&(xyz<=1))):
        raise ValueError("Invalid particle source")
    n = len(grid)
    q = (xyz*2**level-start)%2**level
    keep = (q<n).all(axis=1)
    q = q[keep]-.5
    base = np.floor(q).astype(int)
    f = q-base
    m = mass[keep].astype(float)
    for offset in CHILD:
        w = np.prod(np.where(offset,f,1-f),axis=1)
        np.add.at(grid,tuple(((base+offset)%n).T),m*w)
    return float(m.sum())


def extract(snapshot, center, level, n, *, anchor_level=None):
    center = np.asarray(center,float)
    if (center.shape!=(3,) or not np.all((0<=center)&(center<1))
            or not 1<=level<=22 or not 8<=n<=2**level or n%2):
        raise ValueError("Invalid cutout geometry")
    anchor = level if anchor_level is None else anchor_level
    if not 1<=anchor<=level:
        raise ValueError("Invalid anchor level")
    start = np.rint(center*2**anchor).astype(int)*2**(level-anchor)-n//2
    with h5py.File(snapshot,"r") as h:
        a,box,h0,om,length,boundary = (float(np.asarray(h["header"].attrs[k]).item())
            for k in ("aexp","boxlen_ini","h0","omega_m","boxlen","nboundary"))
        if not np.all(np.isfinite([a,box,h0,om])) or min(a,box,h0,om)<=0 or length!=1 or boundary!=0:
            raise ValueError("Expected a periodic cosmological unit box")
        units = physical_units(snapshot,a,box,h0,om)
        baryons = gas_grid(h,start,level,n)
        cdm = np.zeros_like(baryons)
        budget = dict(gas=float(baryons.sum()),stars=0.,black_holes=0.,cdm=0.)
        p = h["particles"]
        count = len(p["mass"])
        if any(p[k].shape!=(count,) for k in ("ptypep","mass","x_1","x_2","x_3")):
            raise ValueError("Inconsistent particle fields")
        proxies = 0
        for i in range(0,count,CHUNK):
            sl = slice(i,i+CHUNK)
            species = p["ptypep"][sl]
            if species.dtype.kind not in "iu" or not np.isin(species,(0,1,2)).all():
                raise ValueError("Unsupported particle family")
            proxies += int((species==2).sum())
            xyz = np.column_stack([p[f"x_{d}"][sl] for d in (1,2,3)])
            mass = p["mass"][sl]
            for family,name,grid in ((0,"cdm",cdm),(1,"stars",baryons)):
                selected = species==family
                budget[name] += deposit(grid,xyz[selected],mass[selected],start,level)
        sinks = h.get("sinks")
        nsink = int(np.asarray(sinks.attrs["nsink"]).item()) if sinks is not None else 0
        if nsink<0 or (proxies and not nsink):
            raise ValueError("Sink clouds without physical bodies")
        if nsink:
            ids = sinks["idsink"][:]
            xyz = np.column_stack([sinks[f"xsink_{d}"][:] for d in (1,2,3)])
            mass = sinks["msink"][:]
            if (len(np.unique(ids))!=nsink or ids.shape!=(nsink,) or np.any(ids<=0)
                    or mass.shape!=(nsink,) or np.any(mass<=0)):
                raise ValueError("Invalid physical sink inventory")
            budget["black_holes"] = deposit(baryons,xyz,mass,start,level)
    np.testing.assert_allclose([baryons.sum(),cdm.sum()],
        [budget["gas"]+budget["stars"]+budget["black_holes"],budget["cdm"]],rtol=1e-11,atol=0)
    return baryons*units.mass_msun,cdm*units.mass_msun,dict(
        snapshot=str(snapshot.resolve()),scale_factor=a,unit_source=units.source,
        start=start.tolist(),physical_box_kpc=units.box_kpc,time_seconds=units.time_seconds,
        center_box=center.tolist(),center_grid=(center*2**level-start-.5).tolist(),
        cell_kpc=units.box_kpc/2**level,level=level,mesh=n,domain_sink_proxies_excluded=proxies,
        mass_msun={key:val*units.mass_msun for key,val in budget.items()})


def point_forces(baryons, cdm, meta, at, radial):
    """Project centre-subtracted fields at arbitrary grid points, leaving exterior samples missing."""
    dx = meta["cell_kpc"]
    points = np.vstack([meta["center_grid"],at])
    def sample(field):
        acc = np.stack([map_coordinates(f,points.T,order=1,cval=np.nan) for f in field],axis=1)
        return -np.sum((acc[1:]-acc[0])*radial,axis=1)*1.e6/M_PER_KPC

    # Physical length in kpc, velocity in km/s, mass in solar masses.
    factor = G_CGS*MSUN_G*1.e-12/M_PER_KPC/dx**3
    a0 = A0_CGS*M_PER_KPC*1.e-8
    newton,qumond = discrete_reference(baryons*factor,dx,a0)
    result = dict(baryon=sample(newton),qumond=sample(qumond))
    del newton,qumond
    result["halo"] = sample(fourth_order_force(periodic_poisson((baryons+cdm)*factor,dx),dx))
    return result


def forces(baryons, cdm, meta, radii, normal, major, azimuths=64):
    """Sample all three fixed fields in the same disc frame without saving cubes."""
    r,x,z = map(lambda v:np.asarray(v,float),(radii,major,normal))
    if (r.ndim!=1 or not len(r) or not np.isfinite(r).all() or r[0]<=0 or np.any(np.diff(r)<=0)
            or azimuths<4 or any(v.shape!=(3,) or not 0<np.linalg.norm(v)<np.inf for v in (x,z))):
        raise ValueError("Invalid radii or disc axes")
    x,z = x/np.linalg.norm(x),z/np.linalg.norm(z)
    if abs(x@z)>1.e-10:
        raise ValueError("Disc axes must be perpendicular")
    dx = meta["cell_kpc"]
    center = np.asarray(meta["center_grid"])
    phi = np.arange(azimuths)*(2*np.pi/azimuths)
    radial = np.cos(phi[:,None])*x+np.sin(phi[:,None])*np.cross(z,x)
    at = center+r[:,None,None]*radial/dx
    if at.min()<0 or at.max()>meta["mesh"]-1:
        raise ValueError("Rings cross the cutout boundary")
    samples = point_forces(baryons, cdm, meta, at.reshape(-1,3),
                           np.broadcast_to(radial,at.shape).reshape(-1,3))
    result = {}
    for name, values in samples.items():
        inward = values.reshape(at.shape[:2])
        result[name] = dict(inward_m_s2=inward.tolist(),median_m_s2=np.median(inward,axis=1).tolist())
    return dict(source=meta,radii_kpc=r.tolist(),disc_normal=z.tolist(),major=x.tolist(),
                azimuths_rad=phi.tolist(),fields=result,
                boundary="Periodic cutout, mean density removed, no imposed external field")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("snapshot",type=Path)
    cli.add_argument("output",type=Path)
    for name in ("center","normal","major"):
        cli.add_argument("--"+name,type=float,nargs=3,required=True)
    cli.add_argument("--level",type=int,required=True)
    cli.add_argument("--mesh",type=int,required=True)
    cli.add_argument("--radii-kpc",type=float,nargs="+",required=True)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    data = extract(args.snapshot,args.center,args.level,args.mesh)
    result = forces(*data,args.radii_kpc,args.normal,args.major)
    with args.output.open("x") as stream:
        json.dump(result,stream,allow_nan=False,indent=2)
