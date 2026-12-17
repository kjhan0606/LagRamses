"""Track a candidate initial baryon region with the reserved conserved scalar."""
import argparse
import json
from pathlib import Path
import re

import h5py
import numpy as np
from scipy.io import FortranFile

from check_qumond_cosmo_step import records
from g434_matched_density import grafic_density, snapshot_density
from g434_parent_peak_registration import sphere_indices
from g434_qumond_parent_target import audit
from g434_matched_thermal import CHUNK, N
from lcdm_g205_spatial_refinement_z49 import CHILD_BITS, grid_parent_coordinates

RADIUS = 4
TAG_SLOT = 18


def prepare(parent, registration, target, receipt):
    """Generate the tagged candidate from the original parent IC, with unchanged input geometry."""
    data = json.loads(registration.read_text())
    primary = next(row for row in data["candidates"] if row["sigma"] == 1 and row["final_rank"] == 1)
    center = np.array(primary["nearest_initial_peak"], dtype=int)
    if primary["nearest_initial_rank"] != 1 or data["grid"] != N:
        raise ValueError("Expected the independently registered highest initial peak")
    mask = np.zeros((N,N,N), dtype="<f4")
    mask.ravel()[sphere_indices(center,RADIUS,N)] = 1.
    with FortranFile(parent/"ic_deltab","r") as source:
        header = source.read_record(np.uint8)
    with target.open("xb") as stream:
        with FortranFile(stream,"w") as destination:
            destination.write_record(header)
            # GRAFIC records are z planes with the x index varying fastest.
            for plane in mask.T:
                destination.write_record(np.ascontiguousarray(plane))
    density, header_values = grafic_density(parent/"ic_deltab")
    initial_mass = float(np.sum((1.+density)*mask)/N**3)
    data = dict(initial_center_xyz=center.tolist(), initial_radius_parent_cells=RADIUS,
                initial_cells=int(mask.sum()),initial_radius_comoving_mpc=RADIUS*header_values["cell_mpc"],
                initial_tag_mass_code=initial_mass,registered_z49_peak=primary["final_cell"],tag_slot=TAG_SLOT)
    with receipt.open("x") as output:
        json.dump(data,output,indent=2,allow_nan=False)
        output.write("\n")


def tag_inventory(log, initial_mass):
    text = log.read_text()
    if "Reading file ic8/ic_pvar_00013" not in text or "nvar= 18" not in text:
        raise ValueError("Reserved GRAFIC origin tracer was not read")
    inventory = re.sub(r"RAR_GLOBAL_INVENTORY_V1\s*", "RAR_GLOBAL_INVENTORY_V1", text)
    rows = records(inventory,"RAR_GLOBAL_INVENTORY_V1after_native_birth",33)
    if len(rows) == 0 or not np.isfinite(rows).all() or np.any(rows[:,2] != TAG_SLOT):
        raise ValueError("Invalid native passive-scalar inventory")
    totals = rows[:,3+TAG_SLOT-1]
    errors = totals/initial_mass-1.
    if np.any(abs(errors)>3.e-6):
        raise ValueError("Origin tracer does not conserve the registered gas mass")
    return dict(initial_tag_mass_code=initial_mass,final_tag_mass_code=float(totals[-1]),
                maximum_relative_tag_mass_error=float(np.max(abs(errors))))


def read_tagged(snapshot):
    with h5py.File(snapshot,"r") as data:
        headers = data["header"].attrs
        if (int(headers["levelmin"].item())!=8 or int(headers["nboundary"].item())!=0 or
                headers["boxlen"].item()!=1.):
            raise ValueError("Expected periodic fixed parent")
        amr = data["amr/level_8"]
        hydro = data["hydro/level_8"]
        count = len(amr["xg_1"])
        if 8*count!=N**3:
            raise ValueError("Unexpected parent grid size")
        density = np.empty(N**3,dtype=float)
        tagged = np.empty_like(density)
        seen = np.zeros(N**3,dtype=bool)
        for start in range(0,count,CHUNK):
            stop=min(start+CHUNK,count)
            slab=slice(8*start,8*stop)
            if np.any(amr["son_flag"][slab]):
                raise ValueError("Unexpected refined parent cell")
            centers=np.column_stack([amr[f"xg_{axis}"][start:stop] for axis in (1,2,3)])
            octs=grid_parent_coordinates(centers,8)
            cells=(2*octs[:,None,:]+CHILD_BITS[None,:,:]).reshape(-1,3)
            keys=np.ravel_multi_index(cells.T,(N,N,N))
            if np.any(seen[keys]) or len(np.unique(keys))!=len(keys):
                raise ValueError("Duplicate native parent cell")
            seen[keys]=True
            density[keys]=hydro["uold_1"][slab]
            tagged[keys]=hydro[f"uold_{TAG_SLOT}"][slab]
        if not seen.all() or not np.isfinite(density).all() or not np.isfinite(tagged).all() or np.any(density<=0.):
            raise ValueError("Missing or invalid parent gas fields")
        return density.reshape((N,N,N)),tagged.reshape((N,N,N)),float(headers["aexp"].item())


def inspect_snapshot(snapshot, reference_snapshot, summary, receipt):
    density,tagged,epoch=read_tagged(snapshot)
    ref,headers=snapshot_density(reference_snapshot)
    np.testing.assert_allclose(epoch,headers["aexp"],rtol=1.e-10)
    ref_density=ref+1.
    actual_density=density/density.mean()
    contrast_rms=float(np.sqrt(np.mean(ref**2)))
    delta_difference=float(np.sqrt(np.mean((actual_density-ref_density)**2))/contrast_rms)
    if delta_difference>1.e-7:
        raise ValueError("Passive mask altered parent density beyond the registered tolerance")
    total_tag=float(tagged.mean())
    np.testing.assert_allclose(total_tag,receipt["initial_tag_mass_code"],rtol=3.e-6)
    fraction=tagged/density
    # Transported scalar overshoot is reported; it invalidates exact local
    # fraction interpretation where significant. No clipping is applied.
    bad=(fraction<-1.e-8)|(fraction>1.+1.e-8)
    primary=next(entry for entry in summary["density_peaks"] if entry["gaussian_sigma_parent_cells"]==1)
    rows=[]
    for candidate in primary["candidates"]:
        center=np.array(candidate["cell_index_xyz"],dtype=int)
        for radius in (2,4,8):
            cells=sphere_indices(center,radius,N)
            mass=float(density.ravel()[cells].sum())
            rows.append(dict(center_xyz=center.tolist(),radius_parent_cells=radius,
                             density_contrast=candidate["final_contrast"],
                             tagged_mass_fraction=float(tagged.ravel()[cells].sum()/mass),
                             invalid_fraction_mass=float(density.ravel()[cells][bad.ravel()[cells]].sum()/mass)))
    return dict(reference_relative_density_contrast_rms=delta_difference,global_tag_mass_code=total_tag,
                global_invalid_fraction_mass=float(density[bad].sum()/density.sum()),
                scalar_min=float(fraction.min()),scalar_max=float(fraction.max()),candidate_apertures=rows)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    sub=parser.add_subparsers(dest="action",required=True)
    create=sub.add_parser("prepare")
    for arg in ("parent","registration","target","receipt"):create.add_argument(arg,type=Path)
    check=sub.add_parser("verify")
    check.add_argument("mode",choices=("gate","target"))
    for arg in ("log","receipt"):check.add_argument(arg,type=Path)
    check.add_argument("--snapshot",type=Path)
    check.add_argument("--reference-snapshot",type=Path)
    check.add_argument("--reference-summary",type=Path)
    args=parser.parse_args()
    if args.action=="prepare":
        prepare(args.parent,args.registration,args.target,args.receipt)
        return
    receipt=json.loads(args.receipt.read_text())
    result=audit(args.log,args.mode)
    result.update(tag_inventory(args.log,receipt["initial_tag_mass_code"]))
    if result["stars"] or result["sinks"]:
        raise ValueError("Stellar or sink birth requires a separate tracer inventory")
    if args.mode=="target":
        reference=json.loads(args.reference_summary.read_text())
        np.testing.assert_equal(result["steps"],reference["steps"])
        result.update(inspect_snapshot(args.snapshot,args.reference_snapshot,reference,receipt))
    print(json.dumps(result,indent=2,allow_nan=False))


if __name__=="__main__":
    main()
