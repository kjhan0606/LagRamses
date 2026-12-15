"""Four matched stellar reconstructions with velocity-blind periodic force solves."""
import argparse
import json
import shutil
from pathlib import Path
from types import SimpleNamespace

import numpy as np

from ngc1744_matching import match_report
from ngc1744_forces import run, write_csv
from ngc1744_source import prepare
from ngc1744_rar import RADII, features, subtract
from ngc1744_odd import odd_features
from ngc1744_beam_transfer import covariance, gas_pair, transfer

CASES = {"A": ("P3", False, "P3"), "B": ("P3", True, "P3"),
         "C": ("HI", False, "P3"), "D": ("HI", False, "HI")}


def differences(rows, key, identity):
    for group in zip(*rows, strict=True):
        labels = {k: group[0][k] for k in identity}
        if any(any(row[k] != v for k,v in labels.items()) for row in group):
            raise ValueError("Unmatched contrast apertures")
        values = [r[key] for r in group]
        if not all(v is None or np.isfinite(v) for v in values):
            raise ValueError("Invalid contrast")
        a,b,c,d = values
        valid = None not in values
        yield dict(**labels, statistic=key, **dict(zip(CASES,values,strict=True)),
                   translation=subtract(b,a), reconstruction=subtract(c,b),
                   normalization=subtract(d,c), total=subtract(d,a),
                   same_nonzero_sign=(min(values)>0 or max(values)<0) if valid else None)


def beam_comparison(gas, output, beam_table, *, halos=None, clipped_halos=None, tracer_pairs=None, scalar_pairs=None):
    """Apply the same H I tracer and extra smoothing to all four stored midplanes."""
    beams = {m["configuration"]:covariance(m) for m in beam_table}
    cov = beams["r10_t00"]-beams["r00_t00"]
    tracer = gas/"r00_t00.npz"
    with np.load(tracer) as hi:
        points = np.column_stack((hi["major_arcsec"],hi["minor_arcsec"]))
        flux = hi["hi_msun"]
        clipped = np.maximum(hi["signed_hi_msun"],0.)
    rows = []
    for case in CASES:
        root = output/case
        fields = root/"fields"
        report = json.loads((fields/"report.json").read_text())
        gas_pair(root/"source/sources.json",tracer,report)
        with np.load(fields/"planes.npz") as planes, np.load(fields/"fields.npz") as samples:
            models = {k:planes[k] for k in planes.files}
            if halos is not None:
                from ngc1744_halo_transfer import predictions
                stellar = json.loads((root/"source/sources.json").read_text())["stellar_mass_msun"]
                for morph in ("resolved","circular"):
                    q = [] if tracer_pairs is not None else None
                    halos[case,morph] = list(predictions(points,flux,cov,models,morph,report,stellar,qumond=q))
                    if clipped_halos is not None:
                        clipped_halos[case,morph] = (halos[case,morph] if np.array_equal(flux,clipped)
                            else list(predictions(points,clipped,cov,models,morph,report,stellar,qumond=q)))
                        if q is not None:
                            tracer_pairs[case,morph] = (q[0],q[-1])
            opposite = list(odd_features(RADII,samples))
            def projected(weights):
                rows,scalar = [],{}
                for morph in ("resolved","circular"):
                    rays = []
                    rows.extend(r for r in transfer(points,weights,models,morph,report,cov,
                                empirical=True,scalar_centroids=rays) if r["control"]=="nfw")
                    scalar[morph], = rays
                return rows,scalar
            case_rows,first = projected(flux)
            # Both tracers use the same force planes and emitter velocities.
            alternative,second = ((case_rows,first) if np.array_equal(flux,clipped)
                                  else projected(clipped))
            if scalar_pairs is not None:
                for morph in first:
                    scalar_pairs[case,morph] = first[morph],second[morph]
        for row,ref,alt in zip(case_rows,opposite,alternative,strict=True):
            if any(alt[k]!=row[k] for k in ("morphology","middle_kpc")):
                raise ValueError("Mismatched tracer apertures")
            if row["empirical_direct_los_kms"]!=alt["empirical_direct_los_kms"]:
                raise ValueError("Tracer changed the intrinsic empirical prediction")
            row["clipped_empirical_max_unusable_flux_fraction"] = alt["empirical_max_unusable_flux_fraction"]
            for model in ("qumond","control","empirical"):
                for suffix in ("_smoothed_los_kms","_side_difference_kms"):
                    row["clipped_"+model+suffix] = alt[model+suffix]
            if any(row[k]!=ref[k] for k in ("morphology","middle_kpc")):
                raise ValueError("Mismatched intrinsic and projected rings")
            for k in ("inner_kpc","outer_kpc"):
                row[k] = ref[k]
            # Circular orbits with known systemic speed must recover the force statistic.
            if row["intrinsic_gap_accel_m_s2"] is not None:
                np.testing.assert_allclose(row["intrinsic_gap_accel_m_s2"],ref["excess_over_nfw_m_s2"],
                                           rtol=1e-9,atol=1e-23)
        rows.append(case_rows)
    write_csv(output/"beam_cases.csv",[dict(case=c,**r) for c,group in zip(CASES,rows,strict=True) for r in group])
    identity = ("morphology","inner_kpc","middle_kpc","outer_kpc")
    result = []
    for metric in ("accel_m_s2","centered_accel_m_s2","los_kms"):
        direct = differences(rows,"intrinsic_gap_"+metric,identity)
        smoothed = differences(rows,"smoothed_gap_"+metric,identity)
        for before,after in zip(direct,smoothed,strict=True):
            values = [r[c] for r in (before,after) for c in CASES]
            stable = None if None in values else min(values)>0 or max(values)<0
            result.extend(dict(**r,same_sign_across_beam_and_centres=stable) for r in (before,after))
    write_csv(output/"beam_changes.csv",result)


def experiment(light, gas, output, *, ml, star_height, gas_height, baseline=None, box_scale=1, fill="harmonic", sky_sigma=0):
    if box_scale not in (1,2) or (baseline is None and box_scale != 1):
        raise ValueError("Unexpected centre grid")
    output.mkdir()
    bends, sides, budgets = [], [], []
    for case,(centre,aligned,norm) in CASES.items():
        root = output/case
        root.mkdir()
        source, fields = root/"source", root/"fields"
        if baseline is None:
            prepare(SimpleNamespace(light=light,gas=gas,output=source,centre=centre,aligned=aligned,
                                    stellar_mass_from=norm,config="r00_t00",fill=fill,
                                    aperture=199.5,sky_sigma=sky_sigma,ml=ml))
        else:
            source.mkdir()
            for name in ("sources.json","resolved_disc_map_code.dat.gz","circular_disc_map_code.dat.gz"):
                shutil.copyfile(baseline/case/"source"/name,source/name)
        run(SimpleNamespace(source=source,output=fields,mesh=256 if baseline is None else 512,box_scale=box_scale,
                            star_height=star_height,gas_height=gas_height))
        meta = json.loads((source/"sources.json").read_text())
        report = json.loads((fields/"report.json").read_text())
        budgets.append(dict(case=case,stars=meta["stellar_mass_msun"],gas=meta["gas_mass_msun"],
                            m200=report["m200_msun"],r200=report["r200_kpc"],c200=report["c200"]))
        with np.load(fields/"fields.npz") as data:
            bends.append(list(features(RADII,data)))
            sides.append(list(odd_features(RADII,data)))
    for key in ("stars","gas","m200","r200","c200"):
        group = budgets if key=="gas" else budgets[:3]
        np.testing.assert_allclose([r[key] for r in group],group[0][key],rtol=1e-11,atol=0)
    common = ("morphology","inner_kpc","middle_kpc","outer_kpc")
    match_report({"base":output},CASES,output)
    write_csv(output/"budgets.csv",budgets)
    write_csv(output/"bends_dex.csv",list(differences(bends,"gap_nfw_dex",common+("sector","frame"))))
    write_csv(output/"opposite_m_s2.csv",list(differences(sides,"excess_over_nfw_m_s2",common)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("light","gas","output"):
        parser.add_argument(key,type=Path)
    for option in ("ml","star-height","gas-height"):
        parser.add_argument("--"+option,type=float,required=True)
    args = parser.parse_args()
    experiment(**vars(args))
    archive = Path(__file__).resolve().parents[1]/"results/ngc1744_hi_1737671/measured/summary.json"
    beam_comparison(args.gas,args.output,json.loads(archive.read_text())["maps"])
