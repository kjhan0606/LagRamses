"""Sample conservative marker mass on the same annuli as the CDM census."""
import hashlib
import re

import numpy as np

from lcdm_g205_spatial_refinement_z49 import grid_parent_coordinates

CHUNK = 32768
CHILD = (np.arange(8)[:,None] >> np.arange(3)) & 1


def selection(log):
    digest = hashlib.sha256()
    records = []
    with log.open("rb") as stream:
        for line in stream:
            digest.update(line)
            if b"RAR_BIRTH_MASK" in line:
                records.append(line.decode().strip())
    if len(records)!=1:
        raise ValueError("Need exactly one active RAR birth mask record")
    match = re.fullmatch(r"RAR_BIRTH_MASK slot=18 min_level=\s*(\d+)\s+cut=\s*(\S+)",records[0])
    if not match:
        raise ValueError("Unexpected birth mask layout")
    level = int(match[1])
    cut = float(match[2].replace("D","E").replace("d","e"))
    if not 0<=cut<1:
        raise ValueError("Invalid birth mask cut")
    return dict(log_sha256=digest.hexdigest(),minimum_level=level,cut=cut,slot=18)


def census(h,log,center,frame,edges,half_height,units):
    settings = selection(log)
    min_level = settings["minimum_level"]
    first,last = (int(np.asarray(h["header"].attrs[k]).item()) for k in ("levelmin","nlevelmax"))
    if not 1<=first<=min_level<=last<=22:
        raise ValueError("Inconsistent birth level and mesh")
    n = len(edges)-1
    sums = np.zeros((n,6))
    counts = np.zeros(n,dtype=np.int64)
    max_width = np.zeros(n)
    extent = np.hypot(edges[-1],half_height)/units.box_kpc
    volume = 0
    for level in range(first,last+1):
        name = f"level_{level}"
        if "amr/"+name not in h:
            continue
        amr = h["amr/"+name]
        grids = len(amr["xg_1"])
        if not grids:
            continue
        gas = h["hydro/"+name]
        flags,rho,tag = amr["son_flag"],gas["uold_1"],gas["uold_18"]
        if any(x.shape!=(8*grids,) for x in (flags,rho,tag)):
            raise ValueError("Inconsistent AMR or gas layout")
        dx = 2.**(-level)
        for i in range(0,grids,CHUNK):
            block = slice(8*i,8*(i+CHUNK))
            son = flags[block].reshape(-1,8)
            if not np.isin(son,(0,1)).all():
                raise ValueError("Invalid child flag")
            volume += int(np.count_nonzero(son==0))*8**(last-level)
            xyz = np.column_stack([amr[f"xg_{d}"][i:i+CHUNK] for d in (1,2,3)])
            if not np.isfinite(xyz).all():
                raise ValueError("Nonfinite AMR coordinates")
            parent = grid_parent_coordinates(xyz,level)
            # Every child centre lies within half a leaf width per axis
            # of the parent centre. Keep periodic neighbours of the cylinder.
            delta = (2*parent+1)*dx-center
            near = np.flatnonzero((abs(delta-np.rint(delta))<=extent+.5*dx).all(axis=1))
            if not len(near):
                continue
            j,k = np.nonzero(son[near]==0)
            j = near[j]
            delta = (2*parent[j]+CHILD[k]+.5)*dx-center
            x,y,z = ((delta-np.rint(delta)) @ frame.T * units.box_kpc).T
            index = np.searchsorted(edges,np.hypot(x,y),side="right")-1
            use = (index>=0)&(index<n)&(abs(z)<=half_height)
            if not use.any():
                continue
            ids = index[use]
            d,t = (field[block].reshape(-1,8)[j[use],k[use]].astype(float) for field in (rho,tag))
            if not np.isfinite([d,t]).all() or np.any(d<=0):
                raise ValueError("Invalid sampled gas densities")
            above = t>settings["cut"]*d
            selected = above & (level>=min_level)
            counts += np.bincount(ids,minlength=n)
            np.maximum.at(max_width,ids,dx*units.box_kpc)
            for col,value in enumerate((d,t,d*above,d*selected,d*((t<0)|(t>d)),d*(level>=min_level))):
                sums[:,col] += np.bincount(ids,weights=value,minlength=n)*dx**3
    if volume != 8**last:
        raise ValueError("Incomplete domain leaf volume")
    rows = []
    for count,width,(mass,marked,above,passed,outside,resolved) in zip(counts,max_width,sums,strict=True):
        def fraction(x):
            return float(x/mass) if mass else None
        rows.append(dict(leaf_count=int(count),max_width_kpc=float(width) if count else None,
                         gas_msun=float(mass*units.mass_msun),marked_fraction=fraction(marked),
                         above_cut_mass_fraction=fraction(above),level_mass_fraction=fraction(resolved),
                         passing_both_mass_fraction=fraction(passed),out_of_range_mass_fraction=fraction(outside)))
    return settings,rows
