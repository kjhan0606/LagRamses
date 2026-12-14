"""Matched mesh and periodic box checks for the four NGC 1744 centre choices."""
import argparse
import csv
import json
import math
from pathlib import Path

from ngc1744_matching import match_report
from ngc1744_centres import CASES, beam_comparison, experiment, subtract, write_csv
from ngc1744_rar import GRIDS, sha256


def check_grid(root, grid, reference=None):
    settings = {}
    for case,(centre,aligned,norm) in CASES.items():
        report = json.loads((root/case/"fields/report.json").read_text())
        source = root/case/"source/sources.json"
        meta = json.loads(source.read_text())
        if (meta["centre"],meta["aligned"],meta["stellar_mass_centre"]) != (centre,aligned,norm):
            raise ValueError("Unexpected stellar case")
        if report["solver"] != "discrete_reference" or (report["mesh"],report["box_kpc"]) != grid:
            raise ValueError("Unexpected force grid")
        if report["source_sha256"] != sha256(source):
            raise ValueError("Mismatched source")
        settings[case] = tuple(report[k] for k in ("source_sha256","heights_kpc","m200_msun","r200_kpc","c200"))
    if reference is not None and settings != reference:
        raise ValueError("Changed mass map, heights or halo")
    if any(v[1] != settings["A"][1] for v in settings.values()):
        raise ValueError("Changed heights between cases")
    return settings


def compare(tables):
    keys = ("statistic","morphology","frame","sector","inner_kpc","middle_kpc","outer_kpc")
    for triple in zip(*tables,strict=True):
        identity = {k: triple[0].get(k) for k in keys}
        if any(any(r.get(k)!=v for k,v in identity.items()) for r in triple):
            raise ValueError("Different contrasts or apertures")
        for name in (*CASES,"translation","reconstruction","normalization","total"):
            values = [None if row[name]=="" else float(row[name]) for row in triple]
            if any(v is not None and not math.isfinite(v) for v in values):
                raise ValueError("Nonfinite contrast")
            base,fine,wide = values
            complete = None not in values
            yield dict(**identity,term=name,base=base,fine=fine,wide=wide,
                       mesh_shift=subtract(fine,base),box_shift=subtract(wide,base),
                       same_nonzero_sign=(min(values)>0 or max(values)<0) if complete else None,
                       min_abs=min(map(abs,values)) if complete else None)


def repeat(base, gas, output, beams):
    reference = check_grid(base,GRIDS[0])
    output.mkdir()
    roots = [base,output/"fine",output/"wide"]
    for scale,root in enumerate(roots[1:],1):
        star,hi = reference["A"][1]
        experiment(None,gas,root,ml=None,star_height=star,gas_height=hi,baseline=base,box_scale=scale)
        check_grid(root,GRIDS[scale],reference)
        beam_comparison(gas,root,beams)
    match_report(dict(zip(("base","fine","wide"),roots,strict=True)),CASES,output)
    for file,count in (("bends_dex.csv",108),("opposite_m_s2.csv",18),("beam_changes.csv",108)):
        tables = []
        for root in roots:
            with (root/file).open(newline="") as stream:
                table = list(csv.DictReader(stream))
            if len(table)!=count:
                raise ValueError("Incomplete contrast table")
            tables.append(table)
        write_csv(output/file,list(compare(tables)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("base","gas","output"):
        parser.add_argument(name,type=Path)
    args = parser.parse_args()
    archive = Path(__file__).resolve().parents[1]/"results/ngc1744_hi_1737671/measured/summary.json"
    repeat(args.base,args.gas,args.output,json.loads(archive.read_text())["maps"])
