"""Compare gas energetics in the same Group 434 regions at a matched scale factor."""

import argparse
import json
from pathlib import Path

import h5py
import numpy as np
from scipy.io import FortranFile

from lcdm_g205_spatial_refinement_z49 import CHILD_BITS, grid_parent_coordinates
from ramses_snapshot_units import M_PER_KPC, physical_units

LEVEL = 8
N = 2**LEVEL
CHUNK = 65536


def refmap(path):
    """Read the registered level-8 mask in native x-y-z order."""
    with FortranFile(path, "r") as stream:
        header = stream.read_record(np.uint8)
        if header.size != 48 or tuple(header[:12].view("<i4")) != (N, N, N):
            raise ValueError("Unexpected GRAFIC mask geometry")
        registration = header[12:32].view("<f4").copy()
        data = np.empty((N,N,N),dtype=np.uint8)
        for plane in data:
            values = stream.read_reals("<f4").reshape(N,N)
            if not np.isin(values,(0,1)).all():
                raise ValueError("Expected a binary refinement mask")
            plane[:] = values
    return data.T.copy(), registration


def measure(snapshot, marker):
    with h5py.File(snapshot, "r") as h:
        attrs = h["header"].attrs
        a, om, ob, box, h0, gamma = (float(attrs[name].item()) for name in
                                    ("aexp","omega_m","omega_b","boxlen_ini","h0","gamma"))
        first, last, boundary = (int(attrs[name].item()) for name in ("levelmin","nlevelmax","nboundary"))
        if (first != LEVEL or boundary != 0 or not LEVEL <= last <= 13
                or attrs["boxlen"].item() != 1 or not 0 < ob <= om*(1.+1.e-6)
                or not np.isclose(gamma,5/3,rtol=1.e-14)
                or {"mhd_ct_layout","cosmic_ray_values","dust_energy_field_index"}.intersection(attrs)):
            raise ValueError("Expected the matched ideal-gas AMR format")
        units = physical_units(snapshot,a,box,h0,om)
        expected_volume = np.bincount(marker.ravel(), minlength=2)*8**(last-LEVEL)
        volume = np.zeros(2,dtype=np.int64)
        totals = np.zeros((2,6))
        leaves = np.zeros(2,dtype=np.int64)
        for level in range(first,last+1):
            level_name = f"level_{level}"
            if level_name not in h["amr"]:
                continue
            amr = h["amr"][level_name]
            hydro = h["hydro"][level_name]
            grids = len(amr["xg_1"])
            fields = [hydro[f"uold_{i}"] for i in range(1,6)]
            flags = amr["son_flag"]
            if any(field.shape != (8*grids,) for field in [flags,*fields]):
                raise ValueError("Inconsistent AMR and gas arrays")
            for lo in range(0,grids,CHUNK):
                hi = min(lo+CHUNK,grids)
                slab = slice(8*lo,8*hi)
                son = flags[slab].reshape(-1,8)
                if not np.isin(son,(0,1)).all():
                    raise ValueError("Invalid native child flags")
                cells, child = np.nonzero(son == 0)
                coords = np.column_stack([amr[f"xg_{i}"][lo:hi] for i in (1,2,3)])
                parent = grid_parent_coordinates(coords,level)
                coarse = (2*parent[cells]+CHILD_BITS[child]) >> (level-LEVEL)
                region = marker[tuple(coarse.T)]
                state = np.array([field[slab].reshape(-1,8)[cells,child] for field in fields],
                                 dtype=np.float64)
                rho = state[0]
                if not np.isfinite(state).all() or np.any(rho <= 0):
                    raise ValueError("Invalid conserved gas state")
                momentum = state[1:4]
                kinetic = .5*np.sum(momentum**2,axis=0)/rho
                thermal = state[4]-kinetic
                if not np.isfinite(thermal).all() or np.any(thermal <= 0):
                    raise ValueError("Nonpositive gas internal energy")
                count = np.bincount(region,minlength=2)
                leaves += count
                volume += count*8**(last-level)
                for i, field in enumerate([rho,*momentum,kinetic,thermal]):
                    totals[:,i] += np.bincount(region,weights=field,minlength=2)*2.**(-3*level)
        np.testing.assert_array_equal(volume,expected_volume)
        np.testing.assert_allclose(totals[:,0].sum(),ob/om,rtol=3.e-6,atol=0)
    velocity_unit = units.box_kpc*M_PER_KPC/units.time_seconds/1.e3
    regions = {}
    for i,name in enumerate(("unmarked","initial_zoom_mask")):
        mass = totals[i,0]
        mean = totals[i,1:4]*velocity_unit/mass
        kinetic, thermal = totals[i,4:6]*velocity_unit**2/mass
        if kinetic*2 < mean@mean or mass <= 0:
            raise ValueError("Invalid regional kinetic inventory")
        regions[name] = dict(gas_mass_code=float(mass),gas_mass_msun=mass*units.mass_msun,
                             volume_fraction=float(volume[i]/8**last),gas_leaves=int(leaves[i]),
                             bulk_velocity_kms=mean.tolist(),
                             rms_peculiar_speed_kms=float(np.sqrt(2*kinetic)),
                             rms_about_bulk_kms=float(np.sqrt(2*kinetic-mean@mean)),
                             internal_energy_km2_s2=float(thermal),
                             kinetic_energy_km2_s2=float(kinetic),
                             rms_sound_speed_kms=float(np.sqrt(gamma*(gamma-1.)*thermal)))
    return dict(aexp=a,omega_m=om,omega_b=ob,h0=h0,physical_box_kpc=units.box_kpc,
                unit_velocity_kms=velocity_unit,regions=regions)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("lcdm_mask","qumond_mask","lcdm_snapshot","qumond_snapshot","output"):
        parser.add_argument(name,type=Path)
    parser.add_argument("--qumond-history", action="store_true")
    args = parser.parse_args()
    lcdm_mask, lcdm_registration = refmap(args.lcdm_mask)
    qumond_mask, qumond_registration = refmap(args.qumond_mask)
    np.testing.assert_array_equal(lcdm_registration,qumond_registration)
    np.testing.assert_array_equal(lcdm_mask,qumond_mask)
    lcdm, qumond = [measure(path,lcdm_mask) for path in (args.lcdm_snapshot,args.qumond_snapshot)]
    if args.qumond_history:
        early, late = lcdm, qumond
        np.testing.assert_allclose(
            [early[k] for k in ("omega_m","omega_b","h0")],
            [late[k] for k in ("omega_m","omega_b","h0")],rtol=1.e-12,atol=0)
        np.testing.assert_allclose(early["physical_box_kpc"]/early["aexp"],
                                   late["physical_box_kpc"]/late["aexp"],rtol=1.e-12,atol=0)
        if early["aexp"] >= late["aexp"]:
            raise ValueError("Expected increasing scale factors in the QUMOND history")
        expansion = late["aexp"]/early["aexp"]
        change = {}
        for name, first in early["regions"].items():
            final = late["regions"][name]
            values = {field: final[field]/first[field] for field in
                      ("gas_mass_msun","internal_energy_km2_s2","kinetic_energy_km2_s2",
                       "rms_peculiar_speed_kms","rms_sound_speed_kms")}
            values["internal_energy_times_a2_ratio"] = values["internal_energy_km2_s2"]*expansion**2
            change[name] = values
        report = dict(mask_cells=int(lcdm_mask.sum()),earlier=early,later=late,ratios=change)
    else:
        for field in ("aexp","h0","physical_box_kpc"):
            np.testing.assert_allclose(lcdm[field],qumond[field],rtol=1.e-9,atol=0)
        report = dict(mask_cells=int(lcdm_mask.sum()),LCDM=lcdm,QUMOND=qumond)
    with args.output.open("x") as out:
        json.dump(report,out,indent=2,allow_nan=False)
        out.write("\n")
