"""Joint centre, mask and sky sensitivity at fixed catalogue aperture calibration."""
import argparse
import csv
import json
import math
from pathlib import Path

from ngc1744_matching import match_report
from ngc1744_centres import CASES, beam_comparison, experiment, subtract, write_csv
from ngc1744_centre_grids import check_grid, GRIDS
from ngc1744_sky_margin import baryon_limits, forecast, empirical_control, tracer_control, empirical_tracer

SETTINGS = {f"{fill}_{label}": (fill, sigma)
            for fill in ("harmonic", "mean")
            for label, sigma in (("minus", -1), ("zero", 0), ("plus", 1))}
KEYS = ("statistic","morphology","frame","sector","inner_kpc","middle_kpc","outer_kpc")


def envelope(tables):
    """Keep common sky shifts paired across all masked pixels and centres."""
    for group in zip(*(tables[k] for k in SETTINGS), strict=True):
        identity = {k:group[0].get(k) for k in KEYS}
        if any(any(r.get(k)!=v for k,v in identity.items()) for r in group):
            raise ValueError("Mismatched apertures or contrasts")
        all_cases = []
        for term in (*CASES, "translation","reconstruction","normalization","total","joint"):
            if term == "joint":
                values = all_cases
            else:
                values = [None if r[term]=="" else float(r[term]) for r in group]
                if term in CASES:
                    all_cases.extend(values)
            valid = [x for x in values if x is not None]
            if not all(map(math.isfinite,valid)):
                raise ValueError("Nonfinite photometric response")
            complete = len(valid)==len(values)
            row = dict(**identity,term=term,n_valid=len(valid),
                       minimum=min(valid) if complete else None,
                       maximum=max(valid) if complete else None,
                       same_nonzero_sign=(min(valid)>0 or max(valid)<0) if complete else None,
                       **dict.fromkeys(SETTINGS),sky_span_harmonic=None,sky_span_mean=None,
                       fill_shift_zero=None,interaction=None)
            if term != "joint":
                lo,zero,hi,lo2,zero2,hi2 = values
                row.update(zip(SETTINGS,values,strict=True))
                row.update(sky_span_harmonic=subtract(hi,lo),sky_span_mean=subtract(hi2,lo2),
                           fill_shift_zero=subtract(zero2,zero),
                           interaction=subtract(subtract(hi2,lo2),subtract(hi,lo)))
            yield row


def sweep(light,gas,output,beams,**physics):
    from ngc1744_halo_transfer import audit, cross_tracers, mixture_limits
    samples, clipped_samples, q_pairs, scalar_pairs = {}, {}, {}, {}
    output.mkdir()
    for name,(fill,sigma) in SETTINGS.items():
        root = output/name
        experiment(light,gas,root,fill=fill,sky_sigma=sigma,**physics)
        check_grid(root,GRIDS[0])
        for case in CASES:
            meta = json.loads((root/case/"source/sources.json").read_text())
            if (meta["fill"],meta["sky_sigma"],meta["ml"]) != (fill,sigma,physics["ml"]):
                raise ValueError("Unexpected stellar calibration")
        halos, clipped, pairs, empirical = {}, {}, {}, {}
        beam_comparison(gas,root,beams,halos=halos,clipped_halos=clipped,tracer_pairs=pairs,
                        scalar_pairs=empirical)
        scalar_pairs.update({(name+"/"+case,m):v for (case,m),v in empirical.items()})
        q_pairs.update({(name+"/"+case,m):v for (case,m),v in pairs.items()})
        clipped_samples.update({(name+"/"+case,m):v for (case,m),v in clipped.items()})
        samples.update({(name+"/"+case,m):v for (case,m),v in halos.items()})
    match_report({name:output/name for name in SETTINGS},CASES,output)
    with (output/"ray_terms.csv").open(newline="") as stream:
        limits = baryon_limits(csv.DictReader(stream),SETTINGS,CASES)
    cases = {}
    for name in SETTINGS:
        with (output/name/"beam_cases.csv").open(newline="") as stream:
            cases[name] = list(csv.DictReader(stream))
    full = forecast(cases,CASES)
    (output/"los_margin.json").write_text(json.dumps(full,indent=2,allow_nan=False)+"\n")
    matched = {str(t):forecast(cases,CASES,limits,t) for t in (.03,.05)}
    (output/"los_equal_gbar.json").write_text(json.dumps(matched,indent=2,allow_nan=False)+"\n")
    halo_tests = {k:audit(samples,v) for k,v in {"full":full,**matched}.items()}
    (output/"los_halos.json").write_text(json.dumps(halo_tests,indent=2,allow_nan=False)+"\n")
    controls = {k:empirical_control(cases,v) for k,v in {"full":full,**matched}.items()}
    (output/"los_empirical.json").write_text(json.dumps(controls,indent=2,allow_nan=False)+"\n")
    tracer = {k:tracer_control(cases,v) for k,v in {"full":full,**matched}.items()}
    (output/"los_tracer.json").write_text(json.dumps(tracer,indent=2,allow_nan=False)+"\n")
    scalar = {k:empirical_tracer(cases,v,controls[k],tracer[k]) for k,v in {"full":full,**matched}.items()}
    (output/"los_empirical_tracer.json").write_text(json.dumps(scalar,indent=2,allow_nan=False)+"\n")
    crossed = {k:cross_tracers(halo_tests[k],audit(clipped_samples,v),tracer[k])
               for k,v in {"full":full,**matched}.items()}
    mixtures = {k:mixture_limits(samples,clipped_samples,q_pairs,v,crossed[k],
                                 empirical=(scalar_pairs,controls[k],scalar[k]))
                for k,v in {"full":full,**matched}.items()}
    (output/"los_tracer_mixtures.json").write_text(json.dumps(mixtures,indent=2,allow_nan=False)+"\n")
    (output/"los_halo_tracers.json").write_text(json.dumps(crossed,indent=2,allow_nan=False)+"\n")
    for file,count in (("bends_dex.csv",108),("opposite_m_s2.csv",18),("beam_changes.csv",108)):
        tables = {}
        for name in SETTINGS:
            with (output/name/file).open(newline="") as stream:
                tables[name] = list(csv.DictReader(stream))
            if len(tables[name])!=count:
                raise ValueError("Incomplete contrast table")
        write_csv(output/file,list(envelope(tables)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("light","gas","output"):
        parser.add_argument(key,type=Path)
    for option in ("ml","star-height","gas-height"):
        parser.add_argument("--"+option,type=float,required=True)
    archive = Path(__file__).resolve().parents[1]/"results/ngc1744_hi_1737671/measured/summary.json"
    sweep(**vars(parser.parse_args()),beams=json.loads(archive.read_text())["maps"])
