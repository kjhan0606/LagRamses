"""Compare two evolved CDM zoom cutouts on the union of their pilot selections."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from rar_zoom_equal_gbar import CASES, design, paired_features
from rar_zoom_matched_rar import empirical_log_g

RUNS = ("coarser", "finer")


def check(report, run):
    census = report["resolution_audit"]["census"]
    for key in CASES:
        source = report["cases"][key]["source"]
        for name in ("snapshot", "center_box", "physical_box_kpc", "scale_factor"):
            if source[name] != census[name]:
                raise ValueError("Inconsistent census and source " + name)
        if source["cdm_initial_classes"]["reader"] != census["cdm_initial_classes"]["reader"]:
            raise ValueError("Inconsistent IC reader")
    if run["snapshot"] != census["snapshot"] or run["center_box"] != census["center_box"]:
        raise ValueError("Catalogue match disagrees with snapshot or centre")
    if run["r200c_kpc"] != census["r200c_physical_kpc"]:
        raise ValueError("Catalogue radius mismatch")
    count = census["apertures"][0]["finest_cdm_count"]
    if (type(count) is not int or count < 0 or census["finest_cdm_target_inside_r200c"] != 1_000_000
            or census["finest_cdm_target_met_inside_r200c"] != (count >= 1_000_000)):
        raise ValueError("Invalid finest particle target")
    return census


def profiles(report, key, idx):
    case = report["cases"][key]
    fields = dict(case["fields"], native=report["native"])
    fields["halo_without_coarse"] = case["coarse_cdm"]["baryons_plus_finest_cdm"]
    return {k: np.asarray(v["median_m_s2"],float)[idx] for k,v in fields.items()}


def changes(left, right, w):
    out = {}
    for name in left:
        a,b = left[name],right[name]
        if not np.isfinite([a,b]).all():
            raise ValueError("Invalid force profile")
        if min(a.min(),b.min()) <= 0:
            out[name] = None
            continue
        delta = np.log10(b) - np.log10(a)
        out[name] = dict(ring_changes_dex=delta.tolist(), bend_change_dex=float(w @ delta),
                         absolute_weighted_change_dex=float(abs(w) @ abs(delta)))
    gaps = {}
    for control in ("halo","native","halo_without_coarse"):
        if out[control] is None or out["qumond"] is None:
            gaps[control] = None
            continue
        g = [float(w @ (np.log10(f["qumond"])-np.log10(f[control]))) for f in (left,right)]
        gaps[control] = dict(coarser_dex=g[0],finer_dex=g[1],change_dex=g[1]-g[0])
    return dict(fields=out,qumond_minus_control=gaps)


def bend_range(values, w):
    """Keep whole solutions together, then relax the choice independently at each radius."""
    names = list(values)
    missing = [name for name in names if values[name] is None]
    if missing:
        return dict(unavailable=missing)
    terms = np.stack(list(values.values()))*w
    if not np.isfinite(terms).all():
        raise ValueError("Invalid RAR residuals")
    scores = terms.sum(axis=1)
    lo,hi = terms.argmin(axis=0),terms.argmax(axis=0)
    low,high = float(terms.min(axis=0).sum()),float(terms.max(axis=0).sum())
    margin = max(0.,low,-high)
    return dict(whole_dex=dict(zip(names,scores.tolist(),strict=True)),
                whole_sign_stable=bool(scores.min()>1.e-13 or scores.max() < -1.e-13),
                ring_range_dex=[low,high],ring_sign_stable=margin>1.e-13,
                lower_choices=[names[j] for j in lo],upper_choices=[names[j] for j in hi],
                extra_log_error_to_zero_dex=margin/float(abs(w).sum()) if margin>1.e-13 else 0.)


def residual_comparison(solutions, w):
    """Compare a model with the empirical RAR of its own input disc at each resolution."""
    residuals = {model:{} for model in ("qumond","halo","native","halo_without_coarse")}
    gaps = {model:{} for model in residuals if model!="qumond"}
    for label,fields in solutions.items():
        if not np.isfinite(list(fields.values())).all() or np.any(fields["baryon"]<=0):
            raise ValueError("Invalid force or baryonic reference")
        reference = empirical_log_g(fields["baryon"])
        for model,rows in residuals.items():
            g = fields[model]
            rows[label] = np.log10(g)-reference if np.all(g>0) else None
        for model,rows in gaps.items():
            q,c = residuals["qumond"][label],residuals[model][label]
            # Cancel the common reference before rounding or taking extrema.
            rows[label] = (None if q is None or c is None else
                           np.log10(fields["qumond"])-np.log10(fields[model]))
    return dict(relative_to_empirical={k:bend_range(v,w) for k,v in residuals.items()},
                qumond_minus_control={k:bend_range(v,w) for k,v in gaps.items()})


def disc_comparison(reports,radius):
    """Keep the local mass census separate from the nonlocal force response."""
    discs = [x["resolution_audit"]["census"].get("disc_annuli") for x in reports]
    if all(d is None for d in discs):
        return None
    if any(d is None or len(d["rings"])!=len(radius) for d in discs):
        raise ValueError("Need a disc annulus per radius in both runs")
    def geometry(d):
        return d["half_height_kpc"],[(row["inner_kpc"],row["outer_kpc"]) for row in d["rings"]]
    height,bounds = geometry(discs[0])
    if (geometry(discs[1])!=(height,bounds) or not 0<height<np.inf
            or any(not 0<=lo<=r<hi<np.inf for r,(lo,hi) in zip(radius,bounds))
            or any(a[1]!=b[0] for a,b in zip(bounds,bounds[1:]))):
        raise ValueError("Mismatched disc apertures")
    for d,report in zip(discs,reports):
        if any(not np.allclose(d["normal"],report["cases"][k]["disc_normal"],rtol=0,atol=1.e-12)
               for k in CASES):
            raise ValueError("Particle and gravity disc frames differ")
    masks = [d.get("birth_mask") for d in discs]
    same_cut = all(m is not None for m in masks) and masks[0]["cut"]==masks[1]["cut"]
    def delta(old,new,key):
        x,y = old[key],new[key]
        return None if x is None or y is None else y-x

    rows = []
    for i,r in enumerate(radius):
        row = dict(radius_kpc=float(r))
        for name,d,report in zip(RUNS,discs,reports):
            aperture = d["rings"][i]
            audit = report["resolution_audit"]["rings"][i]
            if audit["radius_physical_kpc"]!=r:
                raise ValueError("Unmatched force radius")
            shifts = audit["full_minus_retained_log_force_dex"]
            for k in CASES:
                case = report["cases"][k]
                full = case["fields"]["halo"]["median_m_s2"][i]
                kept = case["coarse_cdm"]["baryons_plus_finest_cdm"]["median_m_s2"][i]
                if not np.isfinite([full,kept]).all():
                    raise ValueError("Invalid CDM force")
                if min(full,kept)<=0:
                    if shifts[k] is not None:
                        raise ValueError("Unexpected shift for nonpositive force")
                elif shifts[k] is None or not np.isclose(shifts[k],np.log10(full)-np.log10(kept),
                                                          rtol=1.e-10,atol=1.e-12):
                    raise ValueError("Inconsistent ring force shift")
            row[name] = dict(annulus=aperture,full_minus_retained_dex=shifts)
        old,new = [d["rings"][i] for d in discs]
        row["coarse_mass_fraction_change"] = delta(old,new,"coarser_fraction_of_cdm_mass")
        if same_cut:
            row["above_cut_mass_fraction_change"] = delta(
                old["gas_marker"],new["gas_marker"],"above_cut_mass_fraction")
        rows.append(row)
    return dict(half_height_kpc=height,common_marker_cut=same_cut,rings=rows)


def removal_response(rows,idx,w,case,comparison):
    """Signed change in Q minus halo gap when coarse particles are removed."""
    shifts = [[rows[i][run]["full_minus_retained_dex"][case] for i in idx] for run in RUNS]
    if any(None in x for x in shifts):
        return None
    weighted = np.asarray(shifts)*w
    total = weighted.sum(axis=1)
    gaps = comparison["qumond_minus_control"]
    if gaps["halo"] is None or gaps["halo_without_coarse"] is None:
        raise ValueError("Inconsistent coarse force availability")
    expected = [gaps["halo_without_coarse"][run+"_dex"]-gaps["halo"][run+"_dex"] for run in RUNS]
    np.testing.assert_allclose(total,expected,atol=1.e-12,rtol=1.e-10)
    delta = weighted[1]-weighted[0]
    return dict(coarser_dex=float(total[0]),finer_dex=float(total[1]),
                change_dex=float(delta.sum()),ring_changes_dex=delta.tolist(),
                absolute_sum_dex=float(abs(delta).sum()))


def compare(coarser, finer, plan):
    reports = (coarser,finer)
    if any(not isinstance(plan[k],str) or not plan[k].strip()
           for k in ("parent_halo","phase_reference","physics_reference","frame_rule")):
        raise ValueError("Missing halo, phase, physics or frame provenance")
    a,b = [check(report,plan[k]) for k,report in zip(RUNS,reports)]
    if a["snapshot"] == b["snapshot"] or a["cdm_initial_classes"]["reader"] == b["cdm_initial_classes"]["reader"]:
        raise ValueError("Expected separate snapshots and IC readers")
    if not 0 < b["finest_cdm_particle_mass_msun"] < a["finest_cdm_particle_mass_msun"] < np.inf:
        raise ValueError("Expected decreasing CDM particle mass")
    for k in ("scale_factor","physical_box_kpc"):
        if not 0 < a[k] < np.inf or not np.isclose(a[k],b[k],atol=0,rtol=1.e-10):
            raise ValueError("Different epoch or box")
    for key in CASES:
        x,y = [report["cases"][key] for report in reports]
        if (x["azimuths_rad"] != y["azimuths_rad"] or
                any(x["source"][k]!=y["source"][k] for k in ("level","mesh"))):
            raise ValueError("Unmatched reconstruction or azimuths")
    scans = [paired_features(report,plan["tolerance_dex"],pilot=plan) for report in reports]
    def index(scan):
        return {(p["stride"],*p["inner_kpc"],*p["outer_kpc"]):p for p in scan["pairs"]}
    l,r = map(index,scans)
    radius = np.asarray(plan["radii_kpc"])
    disc = disc_comparison(reports,radius)
    pairs = []
    for key in sorted(l.keys() | r.keys()):
        row = l.get(key) or r[key]
        idx = np.searchsorted(radius,key[1:])
        w = design(radius,[row],balance=True)[0,idx]
        state = {}
        for label,selection in zip(RUNS,(l,r)):
            p = selection.get(key)
            state[label] = ("outside_selection" if p is None else
                            "nonpositive_force" if p["status"]!="measured" else
                            "native_unresolved" if not p["native_support_certified"] else "supported")
        widths = [np.asarray(report["native"]["max_width_kpc"])[idx] for report in reports]
        pair = dict(stride=key[0],radii_kpc=list(key[1:]),state=state,
                    width_ratio_finer_to_coarser=(widths[1]/widths[0]).tolist(),
                    all_widths_decreased=bool(np.all(widths[1]<widths[0])))
        # The halo census and the widest sampled native leaf constrain
        # different scales. Keep lower-resolution controls in the report.
        pair["sampling"] = {}
        for label,census,local in zip(RUNS,(a,b),widths,strict=True):
            count = census["apertures"][0]["finest_cdm_count"]
            pair["sampling"][label] = dict(
                finest_cdm_count=count,
                maximum_width_kpc=float(local.max()),
                radii_at_or_above_100pc_kpc=radius[idx[local>=.1]].tolist(),
                meets_count_and_width=bool(count>=1_000_000 and local.max()<.1))
        pair["matched_sampling"] = (all(x=="supported" for x in state.values())
                                    and pair["all_widths_decreased"]
                                    and all(x["meets_count_and_width"] for x in pair["sampling"].values()))
        if all(x=="supported" for x in state.values()):
            fields = {label+"_"+k:profiles(report,k,idx)
                      for label,report in zip(RUNS,reports,strict=True) for k in CASES}
            pair["cases"] = {k:changes(fields["coarser_"+k],fields["finer_"+k],w) for k in CASES}
            pair["rar_bends"] = residual_comparison(fields,w)
            if disc is not None:
                pair["disc_indices"] = idx.tolist()
                pair["coarse_removal_response"] = {
                    k:removal_response(disc["rings"],idx,w,k,pair["cases"][k]) for k in CASES}
        pairs.append(pair)
    return dict(plan=plan,disc_comparison=disc,pairs=pairs,union_count=len(pairs),common_count=len(l.keys() & r.keys()),
                matched_sampling_count=sum(p["matched_sampling"] for p in pairs),
                supported_count=sum("cases" in p for p in pairs),
                census={k:report["resolution_audit"]["census"] for k,report in zip(RUNS,reports)},
                selection_counts={k:s["counts"] for k,s in zip(RUNS,scans)},
                scope="Declared halo match. CDM evolution with fixed-source QUMOND replay at each resolution.")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for label in (*RUNS,"plan","output"):
        cli.add_argument(label,type=Path)
    args = cli.parse_args()
    data = {k:getattr(args,k).read_bytes() for k in (*RUNS,"plan")}
    report = compare(*(json.loads(v) for v in data.values()))
    report["input_sha256"] = {k:hashlib.sha256(v).hexdigest() for k,v in data.items()}
    payload = json.dumps(report,allow_nan=False,indent=2)
    with args.output.open("x") as stream:
        stream.write(payload+"\n")
