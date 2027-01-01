"""Conservative fixed-source cutout from a periodic lagRamses hydro snapshot."""
import argparse
import hashlib
import re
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


def fdm_layout(snapshot, h):
    match = re.fullmatch(r"data_(\d+)\.h5",snapshot.name)
    if not match:
        raise ValueError("FDM requires a numbered snapshot and DM provenance")
    path = snapshot.with_name(f"dm_run_provenance_{match[1]}.txt")
    raw = path.read_bytes()
    header,*lines = raw.decode().splitlines()
    data = {}
    for line in lines:
        key,sep,val = line.partition("=")
        if sep:
            if key.strip() in data:
                raise ValueError("Duplicate DM provenance key")
            data[key.strip()] = val.strip()
    expected = dict(dark_matter_model="fdm",fdm_enabled="T",sidm_enabled="F",
                    fdm_force_accounting="resolved_wave_only",pic_enabled="T" if "particles" in h else "F")
    if (header.strip()!="# dm_run_provenance_v1" or data.get("fdm_use_hjm") not in ("T","F")
            or any(data.get(k)!=v for k,v in expected.items())):
        raise ValueError("Inconsistent FDM provenance")
    attrs = h["header"].attrs
    for key,attr in (("time_code","time"),("aexp","aexp"),("nstep_coarse","nstep_coarse")):
        if not np.isclose(float(data[key]),np.asarray(attrs[attr]).item(),rtol=1.e-13,atol=0.):
            raise ValueError("Wrong FDM snapshot epoch")
    cutoff = int(data["fdm_first_wave_level"]) if data["fdm_use_hjm"]=="T" else 0
    axion = float(data["m_axion_ev"])
    if not 0<axion<np.inf or (data["fdm_use_hjm"]=="T" and not int(np.asarray(attrs["levelmin"]).item())<cutoff<=int(np.asarray(attrs["nlevelmax"]).item())+1):
        raise ValueError("Invalid FDM mass or transition level")
    return dict(first_wave_level=cutoff,axion_mass_ev=axion,provenance_sha256=hashlib.sha256(raw).hexdigest())


def leaf_grid(h, start, level, n, wave=None):
    """Deposit gas or FDM mass in code units and check the leaf volume per target cell."""
    attrs = h["header"].attrs
    first,last = (int(np.asarray(attrs[k]).item()) for k in ("levelmin","nlevelmax"))
    if not 1<=first<=last<=22 or not 1<=level<=22:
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
        if wave is None:
            rho = h[f"hydro/level_{lev}/uold_1"]
        else:
            gravity = h[f"gravity/level_{lev}"]
            if not {"psi_re","psi_im"}.issubset(gravity):
                raise ValueError("Missing FDM fields")
            rho,phase = gravity["psi_re"],gravity["psi_im"]
            if phase.shape!=rho.shape:
                raise ValueError("Inconsistent FDM fields")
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
            if wave is not None:
                imag = phase[block].reshape(-1,8)[near][j,k].astype(float)
                if not np.isfinite(imag).all():
                    raise ValueError("Nonfinite FDM phase or imaginary part")
                if lev>=wave["first_wave_level"]:
                    density = density**2+imag**2
                # Refuse negative HJM density instead of hiding a clipped source.
            if not np.isfinite(density).all() or np.any(density<0):
                raise ValueError("Invalid leaf density")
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
        raise ValueError("Incomplete or overlapping leaf coverage")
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


def extract(snapshot, center, level, n, *, anchor_level=None, fdm=False, ic_reader=None, split_sinks=False):
    """With split_sinks the first result is (gas plus stars, physical sinks or None)."""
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
        wave = fdm_layout(snapshot,h) if fdm else None
        if not fdm and any("psi_re" in g or "psi_im" in g for g in h.get("gravity",{}).values()):
            raise ValueError("Wave fields require explicit FDM mode")
        baryons = leaf_grid(h,start,level,n)
        dark = leaf_grid(h,start,level,n,wave) if fdm else np.zeros_like(baryons)
        budget = dict(gas=float(baryons.sum()),stars=0.,black_holes=0.,cdm=0.)
        p = h.get("particles")
        if p is None and not fdm:
            raise ValueError("Missing particle inventory")
        count = len(p["mass"]) if p is not None else 0
        if p is not None and any(p[k].shape!=(count,) for k in ("ptypep","mass","x_1","x_2","x_3")):
            raise ValueError("Inconsistent particle fields")
        if ic_reader is not None:
            from lcdm_zoom_halo_particles import initial_classes
            if fdm:
                raise ValueError("CDM mass classes require a particle CDM snapshot")
            ref_om,levels,expected,classes = initial_classes(ic_reader)
            if not np.isclose(om,ref_om,rtol=1.e-6,atol=0):
                raise ValueError("Snapshot and IC cosmology disagree")
            coarse = np.zeros_like(dark)
            counts = np.zeros_like(expected)
            coarse_mass = 0.
        proxies = 0
        for i in range(0,count,CHUNK):
            sl = slice(i,i+CHUNK)
            species = p["ptypep"][sl]
            if species.dtype.kind not in "iu" or not np.isin(species,(0,1,2)).all():
                raise ValueError("Unsupported particle family")
            if fdm and np.any(species==0):
                raise ValueError("Mixed FDM and CDM particles are unsupported")
            proxies += int((species==2).sum())
            xyz = np.column_stack([p[f"x_{d}"][sl] for d in (1,2,3)])
            mass = p["mass"][sl]
            for family,name,grid in ((0,"cdm",dark),(1,"stars",baryons)):
                selected = species==family
                budget[name] += deposit(grid,xyz[selected],mass[selected],start,level)
            if ic_reader is not None:
                dm = species==0
                m = mass[dm].astype(float)
                ids = np.searchsorted(-classes[:-1]*.5,-m)
                if not np.allclose(m,classes[ids],rtol=1.e-5,atol=0):
                    raise ValueError("CDM mass outside the initial spectrum")
                counts += np.bincount(ids,minlength=len(levels))
                low = ids!=len(levels)-1
                coarse_mass += deposit(coarse,xyz[dm][low],m[low],start,level)
        if ic_reader is not None:
            if not np.array_equal(counts,expected):
                raise ValueError("Snapshot lacks the full initial CDM census")
            np.testing.assert_allclose(coarse.sum(),coarse_mass,rtol=1.e-11,atol=0)
        sinks = h.get("sinks")
        nsink = int(np.asarray(sinks.attrs["nsink"]).item()) if sinks is not None else 0
        if nsink<0 or (proxies and not nsink):
            raise ValueError("Sink clouds without physical bodies")
        sink_mass = np.zeros_like(baryons) if split_sinks and nsink else None
        if nsink:
            ids = sinks["idsink"][:]
            xyz = np.column_stack([sinks[f"xsink_{d}"][:] for d in (1,2,3)])
            mass = sinks["msink"][:]
            if (len(np.unique(ids))!=nsink or ids.shape!=(nsink,) or np.any(ids<=0)
                    or mass.shape!=(nsink,) or np.any(mass<=0)):
                raise ValueError("Invalid physical sink inventory")
            budget["black_holes"] = deposit(sink_mass if split_sinks else baryons,xyz,mass,start,level)
        if fdm:
            budget["fdm"] = float(dark.sum())
            if budget["fdm"]<=0:
                raise ValueError("Empty FDM cutout")
    if sink_mass is not None:
        np.testing.assert_allclose(sink_mass.sum(), budget["black_holes"], rtol=1.e-11, atol=0)
    np.testing.assert_allclose([baryons.sum(),dark.sum()],
        [budget["gas"]+budget["stars"]+(0 if split_sinks else budget["black_holes"]),budget["fdm" if fdm else "cdm"]],rtol=1e-11,atol=0)
    meta = dict(
        dark_component="fdm" if fdm else "cdm",wave=wave,
        field_epoch="Recomputed from stored sources. Gas and wave clock alignment requires separate verification." if fdm
                    else "Recomputed from stored sources.",
        snapshot=str(snapshot.resolve()),scale_factor=a,unit_source=units.source,
        start=start.tolist(),physical_box_kpc=units.box_kpc,time_seconds=units.time_seconds,
        center_box=center.tolist(),center_grid=(center*2**level-start-.5).tolist(),
        cell_kpc=units.box_kpc/2**level,level=level,mesh=n,domain_sink_proxies_excluded=proxies,
        mass_msun={key:val*units.mass_msun for key,val in budget.items()})


    source = baryons*units.mass_msun
    if split_sinks:
        source = (source, sink_mass*units.mass_msun if budget["black_holes"] else None)
    pair = source,dark*units.mass_msun
    if ic_reader is None:
        return (*pair,meta)
    meta["cdm_initial_classes"] = dict(reader=str(ic_reader.resolve()),levels=levels.tolist(),
        domain_counts=counts.tolist(),mass_code=classes.tolist(),cutout_coarse_msun=coarse_mass*units.mass_msun)
    return (*pair,meta,coarse*units.mass_msun)


def point_forces(baryons, dark, meta, at, radial, *, centres=None, vertical=None, coarse=None, split=None,
                 baryons_only=False, external_newtonian_m_s2=None):
    """Project centre-subtracted fields with an optional uniform field in the QUMOND source."""
    dx = meta["cell_kpc"]
    points = np.vstack([meta["center_grid"],at])
    def sample(field, name=None):
        acc = np.stack([map_coordinates(f,points.T,order=1,cval=np.nan) for f in field],axis=1)
        if name is not None and centres is not None:
            centres[name] = (acc[0]*1.e6/M_PER_KPC).tolist()
        if name is not None and vertical is not None:
            axis, values = vertical
            values[name] = -((acc[1:]-acc[0]) @ axis)*1.e6/M_PER_KPC
        return -np.sum((acc[1:]-acc[0])*radial,axis=1)*1.e6/M_PER_KPC

    # Physical length in kpc, velocity in km/s, mass in solar masses.
    factor = G_CGS*MSUN_G*1.e-12/M_PER_KPC/dx**3
    if baryons_only:
        if external_newtonian_m_s2 is not None:
            raise ValueError("An external field requires the QUMOND solve")
        newton = fourth_order_force(periodic_poisson(baryons*factor,dx),dx)
        return {"baryon": sample(newton,"baryon")}
    a0 = A0_CGS*M_PER_KPC*1.e-8
    external = None
    if external_newtonian_m_s2 is not None:
        external = np.asarray(external_newtonian_m_s2) * (M_PER_KPC / 1.e6)
    newton,qumond = discrete_reference(baryons*factor,dx,a0,external_newtonian=external)
    result = dict(baryon=sample(newton,"baryon"),qumond=sample(qumond,"qumond"))
    del qumond
    if split is not None:
        from rar_zoom_field_split import sample_controls
        split.update(sample_controls(newton,dx,a0,sample))
    del newton
    if dark is None:
        if coarse is not None:
            raise ValueError("A coarse CDM subset requires a dark matter grid")
        return result
    name = "fdm" if meta.get("wave") else "halo"
    result[name] = sample(fourth_order_force(periodic_poisson((baryons+dark)*factor,dx),dx),name)
    if coarse is not None:
        if (name!="halo" or coarse.shape!=dark.shape or not np.isfinite(coarse).all()
                or np.any(coarse<0) or np.any(coarse>dark*(1+1.e-12))):
            raise ValueError("Invalid coarse CDM subset")
        result["coarse"] = sample(fourth_order_force(periodic_poisson(coarse*factor,dx),dx),"coarse")
    return result


def polar_total(r, heights, radial, vertical):
    """Mean polar component of a total field on mirrored planes."""
    mid = len(heights)//2
    z = np.asarray(heights)[mid+1:,None,None]
    radius = np.asarray(r)[None,:,None]
    er = .5*(radial[mid+1:] + radial[mid-1::-1])
    ez = .5*(vertical[mid+1:] - vertical[mid-1::-1])
    return ((radius*ez-z*er)/np.hypot(radius,z)).mean(axis=-1)


def polar_excess(r, heights, inward, down):
    """Odd vertical and even radial excess, averaged on paired mirror rings."""
    h = np.asarray(heights, float)
    if (h.ndim != 1 or len(h)<3 or len(h)%2==0 or h[len(h)//2]!=0
            or not np.all(np.diff(h)>0) or not np.allclose(h,-h[::-1],atol=0,rtol=1.e-12)):
        raise ValueError("Require symmetric increasing heights including zero")
    mid = len(h)//2
    z = h[mid+1:, None, None]
    radius = np.asarray(r)[None,:,None]
    out = {}
    for name in inward:
        if name == "baryon":
            continue
        radial = inward[name]-inward["baryon"]
        vertical = down[name]-down["baryon"]
        if (radial.ndim!=3 or radial.shape[:2]!=(len(h),len(r)) or vertical.shape!=radial.shape
                or not np.isfinite(radial).all() or not np.isfinite(vertical).all()):
            raise ValueError("Invalid mirror samples")
        er = .5*(radial[mid+1:] + radial[mid-1::-1])
        ez = .5*(vertical[mid+1:] - vertical[mid-1::-1])
        polar = (radius*ez-z*er)/np.hypot(radius,z)
        from rar_zoom_spherical import joint
        spherical = joint(r,h[mid+1:],radial[mid].mean(axis=-1),er.mean(axis=-1),ez.mean(axis=-1))
        out[name] = dict(spherical=spherical,total_polar_mean_m_s2=polar_total(r,h,inward[name],down[name]).tolist(),
                         radial_mean_m_s2=er.mean(axis=-1).tolist(),
                         restoring_mean_m_s2=ez.mean(axis=-1).tolist(),
                         polar_mean_m_s2=polar.mean(axis=-1).tolist(),
                         polar_azimuth_std_m_s2=polar.std(axis=-1).tolist())
    return dict(positive_heights_kpc=h[mid+1:].tolist(), fields=out)


def forces(baryons, dark, meta, radii, normal, major, azimuths=64, *, heights=(0.,), layers=None, coarse=None,
           field_split=False):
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
    heights = np.asarray(heights,float)
    if heights.ndim!=1 or not len(heights) or not np.isfinite(heights).all():
        raise ValueError("Invalid height grid")
    mid = len(heights)//2
    if heights[mid]!=0:
        raise ValueError("Expected central midplane")
    at = at[None]+heights[:,None,None,None]*z/dx
    if at.min()<0 or at.max()>meta["mesh"]-1:
        raise ValueError("Rings cross the cutout boundary")
    centres = {}
    down, inward_grid = {}, {}
    split = {} if field_split else None
    samples = point_forces(baryons, dark, meta, at.reshape(-1,3),
                           np.broadcast_to(radial,at.shape).reshape(-1,3),centres=centres,
                           vertical=(z,down) if mid else None,coarse=coarse,split=split)
    if coarse is not None:
        # Subtract at each azimuth before taking a median or converting to speed.
        removed = samples.pop("coarse").reshape(at.shape[:-1])[mid]
        if mid:
            # Retain only the midplane diagnostic, without altering the mirror fields.
            down.pop("coarse")
    result = {}
    for name, values in samples.items():
        stack = values.reshape(at.shape[:-1])
        if mid:
            inward_grid[name] = stack
            down[name] = down[name].reshape(stack.shape)
        if layers is not None and name in ("qumond","halo"):
            layers[name] = stack
        inward = stack[mid]
        result[name] = dict(inward_m_s2=inward.tolist(),median_m_s2=np.median(inward,axis=1).tolist())
    if coarse is not None:
        retained = np.asarray(result["halo"]["inward_m_s2"])-removed
        result["fine_only"] = dict(inward_m_s2=retained.tolist(),median_m_s2=np.median(retained,axis=1).tolist())
    from rar_zoom_matched_rar import empirical_log_g
    for field in result.values():
        field["circular_kms"] = [float(np.sqrt(g*radius*M_PER_KPC)/1000) if g>0 else None
                                 for radius,g in zip(r,field["median_m_s2"])]
        field["rar_residual_dex"] = [float(np.log10(g)-empirical_log_g(b)) if min(g,b)>0 else None
                                     for g,b in zip(field["median_m_s2"],result["baryon"]["median_m_s2"])]
    report = dict(source=meta,radii_kpc=r.tolist(),disc_normal=z.tolist(),major=x.tolist(),
                azimuths_rad=phi.tolist(),fields=result,centre_acceleration_m_s2=centres,
                boundary="Periodic cutout, mean density removed, no imposed external field")
    if field_split:
        from rar_zoom_field_split import ring_controls
        report["field_split"] = ring_controls(samples["baryon"].reshape(at.shape[:-1])[mid],
                                              {k:v.reshape(at.shape[:-1])[mid] for k,v in split.items()})
    if coarse is not None:
        kept = result.pop("fine_only")
        def change(key):
            return [None if a is None or b is None else a-b
                    for a,b in zip(result["halo"][key],kept[key],strict=True)]
        report["coarse_cdm"] = dict(inward_m_s2=removed.tolist(),
            max_abs_inward_m_s2=np.max(abs(removed),axis=1).tolist(),
            baryons_plus_finest_cdm=kept,full_minus_retained_kms=change("circular_kms"),
            full_minus_retained_dex=change("rar_residual_dex"))
    if mid:
        report["polar_excess"] = polar_excess(r, heights, inward_grid, down)
    return report


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("snapshot",type=Path)
    cli.add_argument("output",type=Path)
    for name in ("center","normal","major"):
        cli.add_argument("--"+name,type=float,nargs=3,required=True)
    cli.add_argument("--level",type=int,required=True)
    cli.add_argument("--mesh",type=int,required=True)
    cli.add_argument("--radii-kpc",type=float,nargs="+",required=True)
    cli.add_argument("--heights-kpc",type=float,nargs="+",default=[0.])
    cli.add_argument("--fdm",action="store_true",help="Use pure FDM with the matching DM provenance file")
    cli.add_argument("--field-split",action="store_true",help="Measure local and longitudinal force controls")
    cli.add_argument("--ic-reader",type=Path,help="Verify all CDM mass classes and isolate coarse forces")
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    data = extract(args.snapshot,args.center,args.level,args.mesh,fdm=args.fdm,ic_reader=args.ic_reader)
    result = forces(*data[:3],args.radii_kpc,args.normal,args.major,heights=args.heights_kpc,
                    coarse=data[3] if args.ic_reader is not None else None,field_split=args.field_split)
    with args.output.open("x") as stream:
        json.dump(result,stream,allow_nan=False,indent=2)
