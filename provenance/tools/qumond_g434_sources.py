"""Match Group 434 gas chemistry and configure the coupled QUMOND startup."""
import argparse
import json
from pathlib import Path
import re
import shutil
import struct

import numpy as np

from check_grafic_zoom_reader import HEADER
from check_qumond_cosmo_step import records

LEVELS = range(8, 13)
CHEMISTRY = {"ic_pvar_00001": 0., "ic_pvar_00002": .76, "ic_pvar_00003": .24}
GAS_FIELDS = ("ic_deltab", "ic_velbx", "ic_velby", "ic_velbz", "ic_refmap")


def grafic_header(path):
    with path.open("rb") as handle:
        raw = handle.read(56)
    if len(raw) != 56 or raw[:4] != struct.pack("<i",48) or raw[-4:] != raw[:4]:
        raise ValueError(f"Unexpected GRAFIC header for {path}")
    return raw


def copy_passive(source, destination, gas_header, expected):
    raw = grafic_header(source)
    # Dimensions, geometry and initial epoch agree across both cosmologies.
    if raw[:36] != gas_header[:36]:
        raise ValueError(f"Unmatched passive field geometry or epoch in {source}")
    nx,ny,nz,*_ = HEADER.unpack(raw[4:52])
    size = 4*nx*ny
    marker = struct.pack("<i",size)
    with source.open("rb") as src, destination.open("xb") as dst:
        src.seek(56)
        dst.write(gas_header)
        for _ in range(nz):
            plane = src.read(size+8)
            if len(plane) != size+8 or plane[:4] != marker or plane[-4:] != marker:
                raise ValueError(f"Invalid GRAFIC plane in {source}")
            if not np.all(np.frombuffer(plane,dtype="<f4",count=nx*ny,offset=4)==np.float32(expected)):
                raise ValueError(f"Unmatched primordial abundance in {source}")
            if expected == 0.:
                dst.write(marker)
                dst.seek(size,1)
                dst.write(marker)
            else:
                dst.write(plane)
        if src.read(1):
            raise ValueError(f"Unexpected data after final plane in {source}")


def block(text, name):
    match = re.search(rf"(?mi)^&{name}\s*\n[\s\S]*?^/",text)
    if match is None:
        raise ValueError(f"Missing namelist block {name}")
    return match.group()


def set_value(text, key, value):
    updated,count = re.subn(rf"(?mi)^([ \t]*{key}[ \t]*=).*$",lambda m: f"{m[1]}{value}",text)
    if count != 1:
        raise ValueError(f"Expected one namelist entry {key}")
    return updated


def stage(qumond, lcdm, gas_deck, output):
    for level in LEVELS:
        path = output / f"ic{level}"
        path.mkdir()
        q = qumond / "zoom/ics" / f"level_{level:03d}"
        for name in GAS_FIELDS:
            (path/name).symlink_to((q/name).resolve(strict=True))
        raw = grafic_header(q/"ic_deltab")
        for name, abundance in CHEMISTRY.items():
            copy_passive(lcdm/"full"/f"ic{level}"/name,path/name,raw,abundance)

    deck = gas_deck.read_text()
    for key,value in {"pic":".true.", "sink":".true.", "nparttot":"4194304"}.items():
        deck = set_value(deck,key,value)
    deck = deck.replace(" nparttot=4194304\n"," nparttot=4194304\n npartmax_auto=.false.\n")
    lcdm_deck = (lcdm/"full/effective.nml").read_text()
    physics = block(lcdm_deck,"physics_params")
    physics = set_value(physics,"yieldtablefilename","'ssp/legacy_yield_table_parser_only.asc'")
    physics = """&PHYSICS_PARAMS
 sink_AGN=.true.
 agn=.true.
 smbh=.true.
 bondi=.true.
 spin_bh=.false.
 mad_jet=.false.
 drag=.false.
 agn_coarse_dump=.false.
 Mseed=1.d5
""" + physics.split("\n",1)[1]
    enrichment = block(lcdm_deck,"stellar_enrichment_params").replace("'../ssp/history.nml'","'ssp/history.nml'")
    deck = deck.replace(block(deck,"physics_params"),physics).replace(block(deck,"stellar_enrichment_params"),enrichment)
    deck += """
&SINK_PARAMS
 create_sinks=.true.
 nsinkmax=8
 accretion_scheme='bondi'
 eddington_limit=.true.
/
"""
    deck = deck.replace(" sink=.true.\n"," sink=.true.\n gpu_sink=.false.\n")
    deck = deck.replace(" ivar_refine=0\n"," ivar_refine=0\n sink_refine=.false.\n")
    (output/"effective.nml").write_text(deck)
    shutil.copytree(lcdm/"ssp",output/"ssp")
    print(json.dumps({"levels":list(LEVELS),"primordial_abundances":CHEMISTRY,
                      "chemical_payload_origin":str(lcdm/"full"),"gas_payload_origin":str(qumond/"zoom/ics"),
                      "fixed_refinement_mask":True,"steps":1},indent=2))


def audit(path, resume_from, expected_steps=1, timestep=None, adaptive=False, target_scale=None, timestep_cap=None, registration=None):
    log = path.read_text()
    if "Run completed" not in log or re.search(r"ERROR:|FATAL:|failed to converge|NaN/Inf detected|did not converge",log,re.I):
        raise ValueError("The coupled Group 434 startup did not complete cleanly")
    reference = json.loads(resume_from.read_text()) if resume_from is not None else None
    if reference is None:
        if log.count("IC/namelist omega_b consistent:") < 5 or "RAR_QUMOND_FRESH_V1" not in log:
            raise ValueError("Missing GRAFIC or physical sink initialization receipt")
    elif "RAR_QUMOND_RESTART_CLOCK_V1" not in log or "HDF5: streaming restore with saved Hilbert ownership" not in log:
        raise ValueError("Missing synchronized QUMOND restart or distributed restore receipt")
    field = records(log,"RAR_QUMOND_PUBLICATION_V1",10)
    end = records(log,"RAR_QUMOND_EVOLVE_END_V1",5)
    if target_scale is not None:
        if not adaptive or reference is None or not 0 < len(end) <= expected_steps:
            raise ValueError("Scale-factor stop requires a bounded adaptive continuation")
        if not np.isfinite(target_scale) or not reference["final_scale_factor"] < target_scale <= 1.0:
            raise ValueError("Invalid target scale factor")
        expected_steps = len(end)
    if len(field)<2*expected_steps+1 or end.shape!=(expected_steps,5):
        raise ValueError("Missing synchronized steps or gravity fields")
    if field[:,2].min()<1_000_000 or np.max(abs(field[:,5:7]))>1e-9:
        raise ValueError("Inaccurate gravity fields")
    regrids = records(log, "RAR_QUMOND_MPI_REGRID_V1", 4) if adaptive else np.empty((0, 4))
    if np.max(abs(field[:,7]))>1e-12 or (not adaptive and not np.all(field[:,2]==field[0,2])):
        raise ValueError("Unexpected source integral or change to the fixed initial topology")
    if adaptive:
        if reference is None and registration is None and (field[0,2] != 72_006_460 or log.count("ic_pvar_00013") < 5):
            raise ValueError("Initial zoom does not match the verified mesh or tracer inputs were not read")
        if reference is None and registration is not None:
            registered=json.loads(registration.read_text())
            levels=registered["levels"]
            last = registered.get("finest_ic",13)
            if last not in (13,14) or set(levels)!={str(i) for i in range(8,last+1)}:
                raise ValueError("Unexpected registered zoom hierarchy")
            if log.count("IC/namelist omega_b consistent:")<len(levels) or log.count("ic_pvar_00013")<len(levels):
                raise ValueError("The extended signed gas fields and tracers were not all read")
            finest=[int(count) for count in re.findall(rf"Level\s+{last}\s+has\s+(\d+)\s+grids",log)]
            if not finest or finest[-1]*8<levels[str(last)]["marked_cells"]:
                raise ValueError("Insufficient native finest-level cells for the registered mask")
        if len(regrids):
            np.testing.assert_array_equal(regrids[:, 2], np.r_[field[0,2], regrids[:-1,3]])
            np.testing.assert_equal(regrids[-1,3], field[-1,2])
        else:
            np.testing.assert_equal(field[-1,2], field[0,2])
    inventory = re.sub(r"RAR_GLOBAL_INVENTORY_V1\s*","RAR_GLOBAL_INVENTORY_V1",log)
    gas = records(inventory,"RAR_GLOBAL_INVENTORY_V1before_native_return",33)
    endpoint = records(inventory,"RAR_GLOBAL_INVENTORY_V1after_native_birth",33)
    for row in (gas,endpoint):
        if (row.shape!=(expected_steps,33) or (not adaptive and np.any(row[:,21]!=field[0,2]))
                or np.any(row[:,22]!=0) or np.any(row[:,[23,29,30,31]])):
            raise ValueError("Invalid particle census or coverage")
        if np.any(row[:,3]<=0.) or not np.isfinite(row).all():
            raise ValueError("Invalid final gas inventory")
    heat = records(re.sub(r"RAR_GLOBAL_INVENTORY_V2\s*","RAR_GLOBAL_INVENTORY_V2",log),
                   "RAR_GLOBAL_INVENTORY_V2after_cooling",35)
    birth = re.sub(r"RAR_NATIVE_SINK_INVENTORY_V1\s*","RAR_NATIVE_SINK_INVENTORY_V1",log)
    sink = records(birth,"RAR_NATIVE_SINK_INVENTORY_V1after_creation",13)
    if sink.shape!=(expected_steps,13):
        raise ValueError("Missing sink source census")
    initial_scale = .01 if reference is None else reference["final_scale_factor"]
    expected_step = 0 if reference is None else reference.get("final_coarse_step", reference["completed_steps"])
    epochs = np.arange(expected_step, expected_step+expected_steps)
    for ledger in (end, gas, endpoint, sink):
        np.testing.assert_array_equal(ledger[:,0], epochs)
    np.testing.assert_array_equal(np.unique(heat[:,0]), epochs)
    np.testing.assert_array_equal(np.unique(field[:,0]), epochs)
    if not np.all(np.diff(np.r_[initial_scale, gas[:,1]])>0.):
        raise ValueError("Non-increasing expansion epoch")
    if target_scale is not None and not np.r_[initial_scale, gas[:,1]][-2] < target_scale <= gas[-1,1]:
        raise ValueError("Final step did not contain the first crossing of the target scale factor")
    np.testing.assert_allclose(gas[:,1], endpoint[:,1], rtol=0., atol=1e-14)
    np.testing.assert_allclose(end[:,2]-end[:,1], end[:,3], rtol=0., atol=1e-11)
    np.testing.assert_allclose(end[1:,1], end[:-1,2], rtol=0., atol=1e-11)
    np.testing.assert_allclose(field[[0,-1],1], [end[0,1],end[-1,2]], rtol=0., atol=1e-11)
    if timestep is not None:
        np.testing.assert_allclose(end[:,3], timestep, rtol=0., atol=1e-12)
    if timestep_cap is not None and (np.any(end[:,3] <= 0) or np.any(end[:,3] > timestep_cap + 1e-12)):
        raise ValueError("Timestep outside the registered cap")
    if reference is not None:
        if adaptive or "final_time" in reference:
            np.testing.assert_allclose(end[0,1], reference["final_time"], rtol=0., atol=1e-11)
        if field[0,2] != reference.get("final_leaves", reference["leaves"]) or not np.isclose(field[0,-1],reference["rms_force"][-1],rtol=5e-8,atol=0.):
            raise ValueError("Restored mesh or initial force differs from the checkpoint")
        if not adaptive and not np.allclose(endpoint[:,3],reference["gas_mass"],rtol=1e-11,atol=0.):
            raise ValueError("Gas mass changed across the fixed-mesh continuation")
    print(json.dumps(dict(leaves=int(field[0,2]),initial_scale_factor=initial_scale,final_scale_factor=gas[-1,1],
                          completed_steps=len(end),final_coarse_step=expected_step+len(end),final_leaves=int(field[-1,2]),regrids=regrids.tolist(),stars=int(endpoint[-1,24]),sinks=int(sink[-1,2]),
                          gas_mass=float(endpoint[-1,3]),iterations=field[:,3:5].astype(int).tolist(),
                          initial_time=float(end[0,1]),final_time=float(end[-1,2]),timesteps=end[:,3].tolist(),
                          final_gas_momentum=endpoint[-1,4:7].tolist(),final_gas_energy=float(endpoint[-1,7]),
                          relative_residuals=field[:,5:7].tolist(),rms_force=field[:,-1].tolist()),indent=2))


def compare_timesteps(full_path, half_path):
    full = json.loads(full_path.read_text())
    half = json.loads(half_path.read_text())
    np.testing.assert_allclose(full["timesteps"], [0.085], rtol=0., atol=1e-12)
    np.testing.assert_allclose(half["timesteps"], [0.0425, 0.0425], rtol=0., atol=1e-12)
    compare_endpoints(full, half)


def compare_endpoints(full, half):
    for key in ("initial_time", "final_time", "initial_scale_factor", "final_scale_factor"):
        np.testing.assert_allclose(full[key], half[key], rtol=0., atol=1e-11)
    for key in ("leaves", "stars", "sinks"):
        if full[key] != half[key]:
            raise ValueError(f"Unmatched endpoint {key}")
    initial_force = half["rms_force"][0]
    np.testing.assert_allclose(full["rms_force"][0], initial_force, rtol=5e-8, atol=0.)
    force_difference = abs(full["rms_force"][-1]-half["rms_force"][-1])
    force_evolution = abs(half["rms_force"][-1]-initial_force)
    print(json.dumps(dict(
        final_redshift=1./half["final_scale_factor"]-1.,
        relative_gas_mass_difference=abs(full["gas_mass"]/half["gas_mass"]-1.),
        relative_gas_energy_difference=abs(full["final_gas_energy"]/half["final_gas_energy"]-1.),
        gas_momentum_difference_code_units=float(np.linalg.norm(
            np.subtract(full["final_gas_momentum"], half["final_gas_momentum"]))),
        rms_force_difference=force_difference,
        rms_force_difference_relative_to_final_rms=force_difference/half["rms_force"][-1],
        rms_force_difference_relative_to_evolution=(
            force_difference/force_evolution if force_evolution>0. else None),
    ),indent=2,allow_nan=False))



def compare_adaptive_epoch(full_path, control_path):
    full, control = [json.loads(path.read_text()) for path in (full_path, control_path)]
    np.testing.assert_allclose(full["timesteps"], np.full(8, .17), rtol=0., atol=1.e-12)
    np.testing.assert_allclose(control["timesteps"], np.full(16, .085), rtol=0., atol=1.e-12)
    np.testing.assert_equal(full["final_leaves"], control["final_leaves"])
    if full["regrids"] or control["regrids"]:
        raise ValueError("Fixed-mesh timestep comparison encountered a regrid")
    compare_endpoints(full, control)


def compare_adaptive_probe(full_path, control_path, parent_path):
    full = json.loads(full_path.read_text())
    parent = json.loads(parent_path.read_text())
    log = control_path.read_text()
    steps = records(log, "RAR_QUMOND_EVOLVE_END_V1", 5)
    fields = records(log, "RAR_QUMOND_PUBLICATION_V1", 10)
    start = full["final_coarse_step"] - 1
    control_steps = steps[np.isin(steps[:, 0], (start, start + 1))]
    np.testing.assert_array_equal(control_steps[:, 0], [start, start + 1])
    np.testing.assert_allclose(control_steps[:, 3], [0.085, 0.085], rtol=0., atol=1e-12)
    np.testing.assert_allclose(full["timesteps"], [0.17], rtol=0., atol=1e-12)
    inventory = re.sub(r"RAR_GLOBAL_INVENTORY_V1\s*", "RAR_GLOBAL_INVENTORY_V1", log)
    gas = records(inventory, "RAR_GLOBAL_INVENTORY_V1after_native_birth", 33)
    final, = gas[gas[:, 0] == start + 1]
    birth = re.sub(r"RAR_NATIVE_SINK_INVENTORY_V1\s*", "RAR_NATIVE_SINK_INVENTORY_V1", log)
    sink = records(birth, "RAR_NATIVE_SINK_INVENTORY_V1after_creation", 13)
    sink_final, = sink[sink[:, 0] == start + 1]
    used = fields[np.isin(fields[:, 0], (start, start + 1))]
    np.testing.assert_allclose(used[[0, -1], 1], control_steps[[0, -1], [1, 2]], rtol=0., atol=1e-11)
    if full["final_leaves"] != int(used[-1, 2]) or full["regrids"] or np.any(used[:, 2] != used[0, 2]):
        raise ValueError("Unmatched adaptive meshes across the timestep comparison")
    half = dict(initial_time=control_steps[0, 1], final_time=control_steps[-1, 2],
                initial_scale_factor=parent["final_scale_factor"], final_scale_factor=final[1],
                leaves=int(used[0, 2]), stars=int(final[24]),
                sinks=int(sink_final[2]), rms_force=used[:, -1], gas_mass=final[3],
                final_gas_energy=final[7], final_gas_momentum=final[4:7])
    compare_endpoints(full, half)


def compare_gravity(newton_path, *qumond_paths):
    newton = json.loads(newton_path.read_text())
    first, *continuations = [json.loads(path.read_text()) for path in qumond_paths]
    qumond = first.copy()
    if continuations:
        previous = first
        for next_segment in continuations:
            for start, end in (("initial_time", "final_time"),
                               ("initial_scale_factor", "final_scale_factor"),
                               ("leaves", "final_leaves")):
                np.testing.assert_allclose(next_segment[start], previous[end], rtol=0., atol=1.e-11)
            prior_step = previous.get("final_coarse_step", previous["completed_steps"])
            np.testing.assert_equal(next_segment["final_coarse_step"],
                                    prior_step + next_segment["completed_steps"])
            for key in ("timesteps", "iterations", "rms_force", "regrids"):
                qumond[key] = qumond[key] + next_segment[key]
            qumond["completed_steps"] += next_segment["completed_steps"]
            previous = next_segment
        for key in ("final_time", "final_scale_factor", "final_coarse_step", "final_leaves",
                    "stars", "sinks", "gas_mass", "final_gas_energy", "final_gas_momentum"):
            qumond[key] = previous[key]
    for key in ("leaves", "completed_steps"):
        np.testing.assert_equal(newton[key], qumond[key])
    np.testing.assert_equal(newton["final_coarse_step"], qumond.get("final_coarse_step", qumond["completed_steps"]))
    for key in ("initial_time", "final_time", "timesteps", "initial_scale_factor", "final_scale_factor"):
        np.testing.assert_allclose(newton[key], qumond[key], rtol=0., atol=1e-11)
    if np.any(np.asarray(newton["iterations"])[:, 1] != 0):
        raise ValueError("Newtonian control ran a phantom-density solve")
    if not np.any(np.asarray(qumond["iterations"])[:, 1] > 0):
        raise ValueError("QUMOND reference lacks a phantom-density solve")
    np.testing.assert_allclose(newton["gas_mass"], qumond["gas_mass"], rtol=1e-11, atol=0.)
    rows = {
        tag: {key: model[key] for key in ("final_leaves", "regrids", "stars", "sinks", "gas_mass",
                                         "final_gas_energy", "final_gas_momentum", "rms_force")}
        for tag, model in (("Newton_baryons", newton), ("QUMOND", qumond))
    }
    print(json.dumps(dict(final_scale_factor=newton["final_scale_factor"],
                          initial_force_ratio=qumond["rms_force"][0]/newton["rms_force"][0],
                          final_force_ratio=qumond["rms_force"][-1]/newton["rms_force"][-1],
                          models=rows), indent=2, allow_nan=False))


def summarize_profile(directory, reference_path):
    """Report the per-solve wall-clock split on the rank with the longest solve."""
    summary = json.loads((directory / "summary.json").read_text())
    reference = json.loads(reference_path.read_text())
    for key in ("leaves", "completed_steps", "iterations", "stars", "sinks"):
        if summary[key] != reference[key]:
            raise ValueError(f"Profile replay differs from the uninstrumented control in {key}")
    for key, tolerance in (("rms_force", 5e-8), ("gas_mass", 1e-11), ("final_scale_factor", 1e-11)):
        np.testing.assert_allclose(summary[key], reference[key], rtol=tolerance, atol=0.)

    ranks = sorted(directory.glob("rank_*.log"), key=lambda path: int(path.stem.split("_")[1]))
    rows = np.array([records(path.read_text(), "RAR_QUMOND_GMRES_PROFILE_V1", 6)
                     for path in ranks])
    expected_solves = np.asarray(summary["iterations"])[np.asarray(summary["iterations"]) > 0]
    if (rows.shape != (16, len(expected_solves), 6) or
            not np.isfinite(rows).all() or np.any(rows < 0.)):
        raise ValueError("Missing or invalid GMRES timing records")
    np.testing.assert_array_equal(rows[:, :, 1], np.broadcast_to(expected_solves, rows[:, :, 1].shape))
    np.testing.assert_array_equal(np.sum(rows[:, :, 0], axis=0), summary["leaves"])
    elapsed = rows[:, :, 2]
    timed_phases = rows[:, :, 3:]
    if np.any(elapsed <= 0.) or np.any(timed_phases.sum(axis=2) > elapsed):
        raise ValueError("Inconsistent non-overlapping GMRES wall-clock intervals")

    jobs = []
    for solve in range(elapsed.shape[1]):
        rank = int(np.argmax(elapsed[:, solve]))
        total = elapsed[rank, solve]
        fft, operator, gram = timed_phases[rank, solve]
        jobs.append(dict(iterations=int(expected_solves[solve]), slowest_rank=rank,
                         total_seconds=total, fft_precondition_seconds=fft,
                         arnoldi_operator_seconds=operator, orthogonalization_seconds=gram,
                         other_seconds=total-fft-operator-gram))
    print(json.dumps(dict(source=str(reference_path), ranks=len(ranks), solves=jobs), indent=2, allow_nan=False))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    mode=parser.add_subparsers(dest="mode",required=True)
    stage_parser=mode.add_parser("stage")
    for name in ("qumond","lcdm","gas_deck","output"):
        stage_parser.add_argument(name,type=Path)
    audit_parser = mode.add_parser("audit")
    audit_parser.add_argument("log",type=Path)
    audit_parser.add_argument("--resume-from",type=Path)
    audit_parser.add_argument("--expected-steps",type=int,default=1)
    audit_parser.add_argument("--timestep",type=float)
    audit_parser.add_argument("--target-scale-factor", type=float)
    audit_parser.add_argument("--timestep-cap", type=float)
    audit_parser.add_argument("--adaptive", action="store_true")
    audit_parser.add_argument("--registration", type=Path)
    compare_parser=mode.add_parser("compare-timesteps")
    compare_parser.add_argument("full",type=Path)
    compare_parser.add_argument("half",type=Path)
    probe_parser = mode.add_parser("compare-adaptive-probe")
    probe_parser.add_argument("full", type=Path)
    probe_parser.add_argument("control", type=Path)
    probe_parser.add_argument("parent", type=Path)
    epoch_parser = mode.add_parser("compare-adaptive-epoch")
    epoch_parser.add_argument("full", type=Path)
    epoch_parser.add_argument("control", type=Path)
    gravity_parser = mode.add_parser("compare-gravity")
    gravity_parser.add_argument("newton", type=Path)
    gravity_parser.add_argument("qumond", type=Path, nargs="+")
    profile_parser = mode.add_parser("summarize-profile")
    profile_parser.add_argument("directory", type=Path)
    profile_parser.add_argument("reference", type=Path)
    args=parser.parse_args()
    if args.mode=="stage":
        stage(args.qumond,args.lcdm,args.gas_deck,args.output)
    elif args.mode=="compare-timesteps":
        compare_timesteps(args.full,args.half)
    elif args.mode=="compare-adaptive-probe":
        compare_adaptive_probe(args.full,args.control,args.parent)
    elif args.mode=="compare-adaptive-epoch":
        compare_adaptive_epoch(args.full,args.control)
    elif args.mode=="compare-gravity":
        compare_gravity(args.newton,*args.qumond)
    elif args.mode=="summarize-profile":
        summarize_profile(args.directory, args.reference)
    else:
        audit(args.log, args.resume_from, args.expected_steps, args.timestep, args.adaptive,
              target_scale=args.target_scale_factor, timestep_cap=args.timestep_cap, registration=args.registration)
