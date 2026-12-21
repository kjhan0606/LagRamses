"""Compare small-scale initial perturbations inside a traced cosmological zoom region."""
import argparse
import json
from pathlib import Path
import re
import struct

import numpy as np
from lcdm_g434_trace_density import grid, traced


def noise_difference(left, right):
    sums = np.zeros(2)
    maximum = 0.
    with left.open("rb") as ref, right.open("rb") as test:
        shape = struct.unpack("<3I", ref.read(12))
        if min(shape)<1 or struct.unpack("<3I",test.read(12))!=shape:
            raise ValueError("White-noise dimensions disagree")
        count = int(np.prod(shape,dtype=np.int64))
        if left.stat().st_size!=12+8*count or right.stat().st_size!=12+4*count:
            raise ValueError("White-noise file length disagrees with precision or shape")
        for start in range(0,count,2**19):
            size = min(2**19,count-start)
            a = np.fromfile(ref,"<f8",size)
            e = np.fromfile(test,"<f4",size).astype("f8") - a
            sums += [a@a, e@e]
            maximum = max(maximum, np.max(abs(e)))
        if not np.isfinite(sums).all() or sums[0]<=0:
            raise ValueError("Invalid white-noise comparison")
    return dict(shape=shape,rms_reference=np.sqrt(sums[0]/count),
                relative_l2=np.sqrt(sums[1]/sums[0]),max_absolute_error=maximum)


def stats(reference, trial):
    diff = trial-reference
    totals = []
    for centering in (None,1):
        ref = reference-reference.mean(axis=centering,keepdims=True)
        error = diff-diff.mean(axis=centering,keepdims=True)
        totals.append([(ref*ref).mean(), (error*error).mean(), (ref*error).mean()])
    return np.array(totals)


def report(components):
    rows = {}
    for name,(power,noise,cross) in zip(("trace_centered","parent_centered"),sum(components),strict=True):
        if not np.isfinite([power,noise,cross]).all() or power<=0:
            raise ValueError("Invalid centered perturbation")
        rows[name] = dict(reference_rms=np.sqrt(power), error_rms=np.sqrt(noise),
                          relative_rms=np.sqrt(noise/power), response_slope=1+cross/power)
    return rows


def measure(root, level):
    seed = Path("/gpfs/kjhan/RAR_QUMOND/initial_conditions/g451_seed_pair_1801685")
    points = np.loadtxt(seed/"points.txt")
    cells = np.floor(points*256).astype(int)
    np.testing.assert_allclose(cells+.5,256*points,rtol=0,atol=1.e-8)
    shift = json.loads((seed/"regions.json").read_text())["g451"]["shift"]
    cells = (cells+shift)%256
    assert len(np.unique(cells,axis=0))==len(cells)==2015
    width = 2**(level-8)
    result = dict(level=level, total_trace_cells=len(cells), cells_per_parent=width**3)
    for model, om in (("l",.315),("q",.0493017)):
        branches = [root/p/model for p in ("double","single")]
        dirs = [b/"ics"/f"level_{level:03d}" for b in branches]
        masks = []
        for branch,folder in zip(branches,dirs,strict=True):
            shifts = re.findall(r"Domain shifted by\s*\(([^)]+)\)",(branch/"music.conf_log.txt").read_text())
            assert shifts and all([int(v) for v in s.split(",")]==shift for s in shifts)
            mask,off = grid(folder/"ic_refmap",99,level,omega_m=om)
            if masks:
                np.testing.assert_array_equal(offset,off)
                assert mask.shape==masks[0].shape
            masks.append(mask)
            offset = off
        def sample(field):
            pair = []
            for mask,folder in zip(masks,dirs,strict=True):
                data,coord = grid(folder/field,99,level,omega_m=om)
                np.testing.assert_array_equal(coord,offset)
                pair.append(traced(mask,data,offset,cells,width))
            return pair

        result[model] = {"density":report([stats(*sample("ic_deltab"))])}
        baryons, cdm, streaming = [],[],[]
        for axis in "xyz":
            b = sample("ic_velb"+axis)
            baryons.append(stats(*b))
            if model=="l":
                c = sample("ic_velc"+axis)
                cdm.append(stats(*c))
                streaming.append(stats(c[0]-b[0],c[1]-b[1]))
        result[model]["baryon_velocity"] = report(baryons)
        if model=="l":
            result[model].update(cdm_velocity=report(cdm), cdm_minus_baryon_velocity=report(streaming))
    if level==12:
        control = json.loads(Path("models.json").read_text())["level_12"]
        species = json.loads(Path("species.json").read_text())["level_12"]
        for model,side in (("l","left"),("q","right")):
            for key,original in (("density","density_contrast"),("baryon_velocity","peculiar_velocity_kms")):
                rms = control[original]["about_parent_cell_means"]["rms_"+side]
                np.testing.assert_allclose(result[model][key]["parent_centered"]["reference_rms"],rms,rtol=1.e-10)
        np.testing.assert_allclose(result["l"]["cdm_minus_baryon_velocity"]["parent_centered"]["reference_rms"],
                                   species["peculiar_velocity_kms"]["about_parent_cell_means"]["difference_rms"],rtol=1.e-9)
    noises = {}
    for i in range(8,level+1):
        name = f"wnoise_{i:04d}.bin"
        for p in ("double","single"):
            assert (root/p/"l"/name).samefile(root/p/"q"/name)
        noises[i] = noise_difference(root/"double/l"/name,root/"single/l"/name)
    result["noise_by_level"] = noises
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root",type=Path)
    parser.add_argument("level",type=int,choices=(9,12))
    args = parser.parse_args()
    with Path("trace.json").open("x") as out:
        json.dump(measure(args.root,args.level),out,indent=2,allow_nan=False)
