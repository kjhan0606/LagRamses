"""Compare matched-time QUMOND leaf fields without interpolating either solution."""
import argparse
import json
from pathlib import Path

import h5py
import numpy as np

from g434_matched_thermal import CHUNK, LEVEL, refmap
from lcdm_g205_spatial_refinement_z49 import CHILD_BITS, grid_parent_coordinates


def read_gas_fields(gas, slab, parents, children):
    hydro = np.array([gas[f"uold_{i}"][slab].reshape(-1, 8)[parents, children]
                      for i in range(1, 6)])
    rho = hydro[0]
    if np.any(rho <= 0) or not np.isfinite(hydro).all():
        raise ValueError("Invalid gas values")
    velocity = hydro[1:4] / rho
    energy = hydro[4] / rho - .5*np.sum(velocity**2, axis=0)
    if np.any(energy <= 0):
        raise ValueError("Nonpositive specific internal energy")
    return rho - 1., velocity, energy


def read_fields(gas, gravity, slab, parents, children):
    thermal = read_gas_fields(gas, slab, parents, children)
    force = np.array([gravity[f"f_{i}"][slab].reshape(-1, 8)[parents, children]
                      for i in range(1, 4)])
    if not np.isfinite(force).all():
        raise ValueError("Invalid force values")
    return (*thermal, force)


def compare(reference, coarser, marker, comparison="timestep", *, directional_jeans=False, step=24):
    if directional_jeans and comparison != "newtonian":
        raise ValueError("Directional response requires the matched Newtonian baryon control")
    keys = ("aexp", "time", "omega_m", "omega_b", "h0", "boxlen", "boxlen_ini", "gamma")
    totals = np.zeros((2, 4, 3))
    volume = np.zeros(2, dtype=np.int64)
    leaves = np.zeros(2, dtype=np.int64)
    with h5py.File(reference, "r") as left, h5py.File(coarser, "r") as right:
        headers = [data["header"].attrs for data in (left,right)]
        np.testing.assert_allclose([headers[0][key].item() for key in keys],
                                   [headers[1][key].item() for key in keys], rtol=1.e-11, atol=0)
        if directional_jeans:
            from g434_jeans_response import JeansResponse
            jeans = JeansResponse(reference, headers[0])
        grids = [[int(h[key].item()) for key in ("levelmin","nlevelmax","nboundary")] for h in headers]
        if grids[0] != grids[1] or grids[0][0] != LEVEL or grids[0][2] != 0:
            raise ValueError("Expected matching periodic Group 434 mesh levels")
        aexp = float(headers[0]["aexp"].item())
        reference_step, candidate_step = [int(h["nstep_coarse"].item()) for h in headers]
        expected_step = 16 if comparison == "timestep" else step
        if (reference_step,candidate_step) != (step,expected_step):
            raise ValueError("Unexpected common-epoch checkpoints")
        enabled = [bool(h["qumond_force_enabled"].item()) for h in headers]
        if enabled != [True, comparison == "timestep"]:
            raise ValueError("Unexpected QUMOND force modes at the two endpoints")
        last = grids[0][1]
        for level in range(LEVEL,last+1):
            label = f"level_{level}"
            present = [label in snapshot["amr"] for snapshot in (left,right)]
            if not any(present):
                continue
            if not all(present):
                raise ValueError(f"Mesh level {level} exists in only one run")
            amr = [snapshot["amr"][label] for snapshot in (left,right)]
            hydro = [snapshot["hydro"][label] for snapshot in (left,right)]
            gravity = [snapshot["gravity"][label] for snapshot in (left,right)]
            length = len(amr[0]["xg_1"])
            if len(amr[1]["xg_1"]) != length:
                raise ValueError(f"Different oct count on level {level}")
            for start in range(0,length,CHUNK):
                stop = min(start+CHUNK,length)
                slab = slice(8*start,8*stop)
                position = [np.column_stack([a[f"xg_{i}"][start:stop] for i in (1,2,3)]) for a in amr]
                np.testing.assert_array_equal(*position)
                son = [a["son_flag"][slab].reshape(-1,8) for a in amr]
                np.testing.assert_array_equal(*son)
                parents, children = np.nonzero(son[0] == 0)
                coarse = (2*grid_parent_coordinates(position[0],level)[parents] +
                          CHILD_BITS[children]) >> (level-LEVEL)
                region = marker[tuple(coarse.T)]
                count = np.bincount(region,minlength=2)
                leaves += count
                volume += count*8**(last-level)
                fields = [read_fields(h,g,slab,parents,children) for h,g in zip(hydro,gravity,strict=True)]
                if directional_jeans:
                    jeans.add(level, region, 1.+fields[0][0], fields[0][2], fields[1][3],
                              parents, children, stop-start)
                for i,(ref,actual) in enumerate(zip(*fields,strict=True)):
                    for j,value in enumerate((ref,actual,actual-ref)):
                        magnitude_sq = np.sum(np.atleast_2d(value)**2,axis=0)
                        totals[:,i,j] += np.bincount(region,weights=magnitude_sq,minlength=2)*8.**(-level)
    np.testing.assert_array_equal(volume,np.bincount(marker.ravel(),minlength=2)*8**(last-LEVEL))
    result = {}
    for i,region in enumerate(("unmarked","initial_zoom_mask")):
        values = {}
        for label,(ref,actual,error) in zip(("density_contrast","velocity","specific_internal_energy","force"),
                                            totals[i], strict=True):
            if ref <= 0:
                raise ValueError(f"Cannot normalize {label} in {region}")
            values[label] = dict(relative_rms_error=float(np.sqrt(error/ref)),
                                 rms_ratio=float(np.sqrt(actual/ref)))
        result[region] = dict(leaves=int(leaves[i]), fields=values)
    report = dict(scale_factor=aexp, reference_step=reference_step, candidate_step=candidate_step, regions=result)
    if directional_jeans:
        report["directional_jeans"] = jeans.report()
    return report


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("reference","coarser","mask","output"):
        parser.add_argument(name,type=Path)
    parser.add_argument("--comparison", choices=("timestep", "newtonian"), default="timestep")
    parser.add_argument("--directional-jeans", action="store_true")
    parser.add_argument("--reference-step", type=int, default=24)
    args=parser.parse_args()
    marker,_=refmap(args.mask)
    with args.output.open("x") as out:
        json.dump(compare(args.reference, args.coarser, marker, args.comparison,
                          directional_jeans=args.directional_jeans, step=args.reference_step),
                  out, indent=2, allow_nan=False)
        out.write("\n")
