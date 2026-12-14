"""Stage fixed NGC 1744 sources and check compiled fields against periodic references."""
import argparse
import gzip
import json
from pathlib import Path
import shutil
from string import Template

import numpy as np

from ddo52_fixed_field import (A0_CGS, GRID_CAPACITY, MODELS, UNITS_TIME_S, check_poisson_source,
                               check_units, discrete_phantom_density, read_uniform_gravity_fields, sha256)
from ngc1744_forces import RADII, midplane, run, sample, source_inputs

LEVEL = 8
CELLS = 2**LEVEL


def stage(args):
    meta, source = source_inputs(args)
    template = Template(Path(__file__).with_name("ddo154_fixed_field.nml.in").read_text())
    heights = np.array(source["exponential_heights_kpc"])/source["box_kpc"]
    for morph in ("resolved","circular"):
        packed = args.source/f"{morph}_disc_map_code.dat.gz"
        if sha256(packed) != meta["packed"][morph]:
            raise ValueError("Unexpected source hash")
        for model in MODELS:
            case = args.root/morph/model
            case.mkdir(parents=True)
            with gzip.open(packed,"rb") as stream, (case/"disc_map_code.dat").open("xb") as out:
                shutil.copyfileobj(stream,out)
            text = template.substitute(mond=".true." if model=="qumond" else ".false.",
                                       gravity_type=-6,profiles=",".join(format(h,".17e") for h in heights),
                                       level=LEVEL,ngridtot=GRID_CAPACITY[LEVEL],unit_time=UNITS_TIME_S,
                                       unit_length=source["unit_length_cm"],unit_density=source["unit_density_g_cm3"],
                                       external_field="0.0,0.0,0.0")
            (case/"effective.nml").write_text(text)


def errors(force, reference, source):
    relative = np.linalg.norm(force-reference)/np.linalg.norm(reference)
    measured = sample(force,RADII,source)
    expected = sample(reference,RADII,source)
    peak = np.max(np.abs(measured[0]-expected[0]),axis=(1,2))
    centre = np.max(np.abs(measured[1]-expected[1]))
    if not np.isfinite([relative,*peak,centre]).all() or relative > 1e-6:
        raise ValueError(f"Invalid compiled force or relative L2 error {relative}")
    return measured, dict(relative_l2=float(relative),max_inward_error_m_s2=float(peak[0]),
                          max_tangential_error_m_s2=float(peak[1]),max_origin_error_m_s2=float(centre))


def analyze(args):
    checks = {}

    def compiled(morph,source,density,refs,planes):
        samples = []
        for model, ref in zip(MODELS,refs,strict=True):
            output = args.root/morph/model/"output_00001"
            check_units(output,source)
            cube, _, box, mesh = read_uniform_gravity_fields(output/"data_00001.h5",("f_1","f_2","f_3","phi"))
            if (box,mesh) != (1,CELLS):
                raise ValueError("Unexpected output mesh")
            measured, record = errors(cube[:3],ref,source)
            key = "newton" if model == "newtonian" else model
            planes[morph+"_"+key] = midplane(cube[:3],source)
            samples.append(measured)
            if model == "newtonian":
                record["baryons"] = check_poisson_source(cube[3],density,1/CELLS)
                phi_n = cube[3].copy()
                a0 = A0_CGS*UNITS_TIME_S**2/source["unit_length_cm"]
                phantom = discrete_phantom_density(cube[:3],1/CELLS,a0)
            else:
                record["phantom"] = check_poisson_source(cube[3]-phi_n,phantom,1/CELLS)
            checks[f"{morph}_{model}"] = record
            del cube
        return samples

    run(args,compiled_samples=compiled)
    (args.output/"checks.json").write_text(json.dumps(checks,indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action",choices=("stage","analyze"))
    parser.add_argument("root",type=Path)
    parser.add_argument("--star-height",type=float,required=True)
    parser.add_argument("--gas-height",type=float,required=True)
    args = parser.parse_args()
    args.mesh, args.box_scale = CELLS, 1
    args.source, args.output = args.root/"source", args.root/"products"
    (stage if args.action=="stage" else analyze)(args)
