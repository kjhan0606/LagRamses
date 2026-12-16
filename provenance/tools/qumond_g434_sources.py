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


def audit(path, resume_from):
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
    if len(field)!=3 or field[:,2].min()<1_000_000 or end.shape!=(1,5) or field[:,5:7].max()>1e-9:
        raise ValueError("Incomplete first step or inaccurate gravity fields")
    if field[:,7].max()>1e-12 or not np.all(field[:,2]==field[0,2]):
        raise ValueError("Unexpected source integral or change to the fixed initial topology")
    inventory = re.sub(r"RAR_GLOBAL_INVENTORY_V1\s*","RAR_GLOBAL_INVENTORY_V1",log)
    gas = records(inventory,"RAR_GLOBAL_INVENTORY_V1before_native_return",33)
    endpoint = records(inventory,"RAR_GLOBAL_INVENTORY_V1after_native_birth",33)
    for row in (gas,endpoint):
        if row.shape!=(1,33) or row[0,21]!=field[0,2] or row[0,22]!=0 or np.any(row[0,[23,29,30,31]]):
            raise ValueError("Invalid particle census or coverage")
        if row[0,3]<=0. or not np.isfinite(row).all():
            raise ValueError("Invalid final gas inventory")
    heat = records(re.sub(r"RAR_GLOBAL_INVENTORY_V2\s*","RAR_GLOBAL_INVENTORY_V2",log),
                   "RAR_GLOBAL_INVENTORY_V2after_cooling",35)
    if len(heat)==0:
        raise ValueError("Missing cooling inventory")
    birth = re.sub(r"RAR_NATIVE_SINK_INVENTORY_V1\s*","RAR_NATIVE_SINK_INVENTORY_V1",log)
    sink = records(birth,"RAR_NATIVE_SINK_INVENTORY_V1after_creation",13)
    if sink.shape!=(1,13):
        raise ValueError("Missing sink source census")
    initial_scale = .01 if reference is None else reference["final_scale_factor"]
    expected_step = 0 if reference is None else 1
    if end[0,0] != expected_step or not np.all(field[:,0]==expected_step) or gas[0,1]<=initial_scale:
        raise ValueError("Incorrect synchronized step or expansion epoch")
    if reference is not None:
        if field[0,2] != reference["leaves"] or not np.isclose(field[0,-1],reference["rms_force"][-1],rtol=5e-8,atol=0.):
            raise ValueError("Restored mesh or initial force differs from the checkpoint")
        if not np.isclose(endpoint[0,3],reference["gas_mass"],rtol=1e-11,atol=0.):
            raise ValueError("Gas mass changed across the fixed-mesh continuation")
    print(json.dumps(dict(leaves=int(field[0,2]),initial_scale_factor=initial_scale,final_scale_factor=gas[0,1],
                          completed_steps=len(end),stars=int(endpoint[0,24]),sinks=int(sink[0,2]),
                          gas_mass=float(endpoint[0,3]),iterations=field[:,3:5].astype(int).tolist(),
                          relative_residuals=field[:,5:7].tolist(),rms_force=field[:,-1].tolist()),indent=2))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    mode=parser.add_subparsers(dest="mode",required=True)
    stage_parser=mode.add_parser("stage")
    for name in ("qumond","lcdm","gas_deck","output"):
        stage_parser.add_argument(name,type=Path)
    audit_parser = mode.add_parser("audit")
    audit_parser.add_argument("log",type=Path)
    audit_parser.add_argument("--resume-from",type=Path)
    args=parser.parse_args()
    if args.mode=="stage":
        stage(args.qumond,args.lcdm,args.gas_deck,args.output)
    else:
        audit(args.log,args.resume_from)
