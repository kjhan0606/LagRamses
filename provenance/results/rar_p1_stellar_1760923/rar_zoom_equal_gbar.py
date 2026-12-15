"""Pair separated rotation-curve features using only their baryonic acceleration."""
import argparse
import hashlib
import json
from itertools import combinations
from pathlib import Path

import numpy as np

from ngc2403_radial_contrast import STRIDES, contrast_weights
from rar_zoom_matched_rar import empirical_log_g

CASES = ("base", "wide", "fine")


def design(radius, rows, *, balance=False):
    """Form outer-minus-inner log-acceleration bends in original ring order."""
    x = np.log10(radius)
    lookup = {r: i for i, r in enumerate(radius)}
    w = np.zeros((len(rows), len(x)))
    for j, row in enumerate(rows):
        outer, inner = 1., -1.
        if balance:
            def product(key):
                return np.prod(np.diff(np.log10(row[key])))
            pi, po = product("inner_kpc"), product("outer_kpc")
            outer, inner = 2*pi/(pi+po), -2*po/(pi+po)
        for name, sign in (("outer_kpc", outer), ("inner_kpc", inner)):
            a, b, c = (lookup[r] for r in row[name])
            right = (x[b]-x[a])/(x[c]-x[a])
            w[j, [a,b,c]] = sign*np.array([right-1., 1., -right])
    return w


def balanced_rectangle(r, row, idx, g, control):
    """Project one fixed pair in base, wide, fine and wide-fine order."""
    keys = (*CASES, "wide_fine")
    fields = ("baryon", "qumond", control)
    if g.shape != (4,3,6) or np.any(g<=0) or not np.isfinite(g).all():
        raise ValueError("Expected four positive six-ring profiles for all three fields")
    weights = design(r, [row], balance=True)[0,idx]
    logs = np.log10(g)
    projection = logs @ weights
    scale = (abs(logs[:,1])+abs(logs[:,2])) @ abs(weights)
    floor = 64*np.finfo(float).eps*np.maximum(1.,scale)
    gap = projection[:,1] - projection[:,2]
    base, wide, fine, wide_fine = gap.tolist()
    # Subtract the same two models at each radius before combining grids.
    terms = (logs[:,1]-logs[:,2])*weights
    interaction = (terms[3]-terms[1])-(terms[2]-terms[0])
    net = (wide_fine-wide)-(fine-base)
    if abs(interaction.sum()-net)>floor.sum():
        raise ArithmeticError("Inconsistent six-ring mesh response")
    return dict(
        weights=weights.tolist(),
        bends_dex={key:dict(zip(fields, v.tolist())) for key,v in zip(keys,projection)},
        **{f"qumond_minus_{control}_dex":dict(zip(keys, gap.tolist()))},
        box_shift_dex=wide-base, mesh_shift_dex=fine-base,
        interaction_dex=net, interaction_by_ring_dex=interaction.tolist(),
        interaction_abs_sum_dex=float(np.sum(abs(interaction))),
        roundoff_floor_dex=dict(zip(keys, floor.tolist())),
        same_nonzero_sign=None if np.any(abs(gap)<=floor) else bool(np.min(gap)>0 or np.max(gap)<0))


def fourth_case(report, data, r):
    """Read an optional fourth midplane profile without modifying sample selection."""
    extra = report["wide_fine"]
    wide = report["cases"]["wide"]
    for key in ("radii_kpc","disc_normal","major","azimuths_rad"):
        if not np.array_equal(extra[key],wide[key]):
            raise ValueError(f"Unmatched wide-fine {key}")
    f,w = extra["source"],wide["source"]
    for key in ("snapshot","center_box","physical_box_kpc","scale_factor","time_seconds","dark_component"):
        if not np.array_equal(f[key],w[key]):
            raise ValueError(f"Unmatched wide-fine {key}")
    if (f["level"]!=w["level"]+1 or f["mesh"]!=2*w["mesh"]
            or not np.array_equal(f["start"],2*np.asarray(w["start"]))):
        raise ValueError("Unaligned wide-fine cutout")
    fields = ("baryon","qumond","halo")
    g = np.asarray([[data[k][name] for name in fields] for k in CASES]+
                   [[extra["fields"][name]["median_m_s2"] for name in fields]],float)
    if g.shape!=(4,3,len(r)) or not np.isfinite(g).all():
        raise ValueError("Invalid wide-fine forces")
    return g


def radial_mesh_limits(radii, physical_box_kpc):
    """Necessary and sufficient geometric bounds for distinct cells along common rays."""
    r = np.asarray(radii,float)
    box = float(physical_box_kpc)
    if (r.ndim!=1 or len(r)<2 or not np.isfinite(r).all() or r[0]<=0
            or np.any(np.diff(r)<=0) or not np.isfinite(box) or box<=2*r[-1]):
        raise ValueError("Invalid radial mesh geometry")
    # m points require m-1 plane crossings. The sum of squared spans
    # along the three axes is smallest for evenly split crossing counts.
    bounds = []
    for size in range(5,len(r)+1):
        q,extra = divmod(size-1,3)
        distance = np.sqrt((3-extra)*(q-1)**2+extra*q**2)
        spans = r[size-1:]-r[:len(r)-size+1]
        i = int(np.argmin(spans))
        bounds.append((float(spans[i]/distance),i,i+size-1))
    limit = min(bounds) if bounds else None
    diagonal = float(np.min(np.diff(np.r_[0.,r]))/np.sqrt(3.))

    def first_level(width):
        return next((level for level in range(1,23) if box/2**level<width),None)

    return dict(necessary_width_below_kpc=limit[0] if limit else None,
                limiting_indices=list(limit[1:]) if limit else None,
                first_level_not_excluded=first_level(limit[0]) if limit else 1,
                sufficient_width_below_kpc=diagonal,
                first_diagonal_safe_level=first_level(diagonal))


def interpolation_weights(points, mesh):
    """Mean trilinear weights over rays before any radial projection or median."""
    points = np.asarray(points, float)
    if (points.ndim != 2 or points.shape[1] != 3 or not len(points)
            or not np.all((points >= 0) & (points <= mesh-1))):
        raise ValueError("Interpolation outside the force cutout")
    lower = np.floor(points).astype(int)
    frac = points-lower
    corners = (np.arange(8)[:,None] >> np.arange(3)) & 1
    nodes = lower[:,None,:]+corners
    weights = np.prod(np.where(corners,frac[:,None,:],1-frac[:,None,:]),axis=2)
    active = weights > 0
    indices = np.ravel_multi_index(nodes[active].T,(mesh,)*3)
    unique, inverse = np.unique(indices,return_inverse=True)
    return dict(zip(unique,np.bincount(inverse,weights[active])/len(points),strict=True))


def interpolation_audit(case):
    """Record shared force samples for the actual cell-centred FFT readout."""
    from functools import lru_cache
    meta = case["source"]
    if "center_grid" not in meta and "cell_kpc" not in meta:
        return lambda indices: None
    center = np.asarray(meta["center_grid"],float)
    dx = meta["cell_kpc"]
    if center.shape != (3,) or not np.isfinite(dx) or dx <= 0:
        raise ValueError("Invalid interpolation geometry")
    r = np.asarray(case["radii_kpc"],float)
    phi = np.asarray(case["azimuths_rad"],float)[:,None]
    x,z = np.asarray(case["major"]),np.asarray(case["disc_normal"])
    radial = np.cos(phi)*x + np.sin(phi)*np.cross(z,x)

    @lru_cache(None)
    def weights(i):
        points = center[None,:] if i==-1 else center+r[i]*radial/dx
        return interpolation_weights(points,meta["mesh"])

    @lru_cache(None)
    def overlap(i,j):
        a,b = weights(i),weights(j)
        shared = a.keys() & b.keys()
        if not shared:
            return None
        return dict(radii_kpc=[0. if i==-1 else float(r[i]),float(r[j])],
                    common_nodes=len(shared),
                    common_weight=float(sum(min(a[k],b[k]) for k in shared)))

    def describe(indices):
        pairs = [overlap(i,j) for i,j in combinations([-1,*map(int,indices)],2)]
        hits = [row for row in pairs if row is not None]
        return dict(disjoint=not hits, overlapping_pairs=hits)
    return describe


def sampled_mesh_limits(case):
    """Exact dyadic cell separation for sampled midplane rays, including cross-angle hits."""
    from functools import lru_cache
    source = case["source"]
    center = np.asarray(source["center_box"],float)
    box = source["physical_box_kpc"]
    r = np.asarray(case["radii_kpc"],float)
    phi = np.asarray(case["azimuths_rad"],float)
    x,z = np.asarray(case["major"],float),np.asarray(case["disc_normal"],float)
    if (center.shape!=(3,) or not np.all((center>=0)&(center<1))
            or phi.ndim!=1 or not len(phi) or not np.isfinite(phi).all()
            or x.shape!=(3,) or z.shape!=(3,) or not np.isfinite(box) or box<=0
            or not np.allclose([x@x,z@z,x@z],[1,1,0],rtol=0,atol=1.e-10)):
        raise ValueError("Invalid disc sampling geometry")
    radial = np.cos(phi[:,None])*x + np.sin(phi[:,None])*np.cross(z,x)
    points = (center + r[:,None,None]*radial/box) % 1
    points = np.minimum(points,np.nextafter(1.,0.))
    # -1 denotes the centre. Keep three integers to avoid overflow at level 22.
    cells = np.floor(np.concatenate([points,np.broadcast_to(center,points[:1].shape)])*2**22).astype(int)

    @lru_cache(None)
    def labels(i,level):
        return set(map(tuple,cells[i] >> (22-level)))

    @lru_cache(None)
    def first(i,j):
        lo,hi = 0,23
        while hi-lo>1:
            level = (hi+lo)//2
            if labels(i,level).isdisjoint(labels(j,level)):
                hi = level
            else:
                lo = level
        return hi

    def describe(indices):
        levels = {(i,j):first(i,j) for i,j in combinations([-1,*map(int,indices)],2)}
        needed = max(levels.values())
        def radius(i):
            return 0. if i==-1 else float(r[i])
        return dict(first_disjoint_level=needed if needed<=22 else None,
                    limiting_radii_kpc=[[radius(i),radius(j)] for (i,j),n in levels.items() if n==needed],
                    base_disjoint=bool(needed<=min(source["level"],22)),
                    fine_disjoint=bool(needed<=min(source["level"]+1,22)))
    return describe


def native_leaf_sets(native, radii, angles):
    """Check the archived midplane identities against the independent sampling counts."""
    if "midplane_leaf_labels" not in native:
        return None
    labels = np.asarray(native["midplane_leaf_labels"])
    if (labels.shape != (len(radii),len(angles)) or not len(angles)
            or labels.dtype.kind not in "iu" or np.any(labels < 0)):
        raise ValueError("Invalid midplane leaf labels")
    rings = [set(row.tolist()) for row in labels]
    if (not np.array_equal((labels == 0).sum(axis=1),native["center_hits"])
            or not np.array_equal([len(s) for s in rings],native["distinct_leaves"])):
        raise ValueError("Leaf labels disagree with native sampling counts")
    lookup = dict(zip(radii,rings,strict=True))
    for window in native["support"]:
        sets = [lookup[r] for r in window["radii_kpc"]]
        disjoint = all(a.isdisjoint(b) for a,b in combinations(sets,2))
        if disjoint != window["disjoint_rings"]:
            raise ValueError("Leaf labels disagree with triplet support")
    return rings


def resolution_shifts(report, row, idx):
    """Propagate per-ring changes through the balanced statistic without reselection."""
    rings = [report["resolution_audit"]["rings"][i] for i in idx]
    r = [x["radius_physical_kpc"] for x in rings]
    if r != row["inner_kpc"]+row["outer_kpc"]:
        raise ValueError("Resolution audit and bend radii differ")
    w = design(r,[row],balance=True)[0]
    def project(field,key):
        shift = [x[field][key] for x in rings]
        if None in shift:
            return None
        return dict(signed_dex=float(w @ shift),
                    absolute_weighted_shift_dex=float(abs(w) @ np.abs(shift)))
    changes = {field:{key:project(field,key) for key in ("baryon","qumond","halo","halo_without_coarse")}
               for field in ("wide_minus_base_dex","fine_minus_base_dex")}
    changes["halo_full_minus_retained"] = {k:project("full_minus_retained_log_force_dex",k) for k in CASES}
    return changes


def pilot_window(r, speed2, idx):
    """Physical kpc and squared baryonic circular speed in (km/s)^2."""
    span = r[idx[-1]] - r[idx[0]]
    return r[idx[0]] >= 1 and .5-1e-12 <= span <= 4+1e-12 and min(speed2[idx]) >= 100


def pilot_labels(plan, r):
    labels = plan["tracers"]
    if (not np.array_equal(plan["radii_kpc"], r) or not isinstance(labels, list)
            or len(labels) != len(r) or any(not isinstance(t,str) or not t.strip() for t in labels)):
        raise ValueError("Require one tracer per planned radius in cutout order")
    return np.array(labels)


def balanced_gas(r, idx, row, rings, data):
    """Compare CDM gas streaming and gravitational bends on the same six rings."""
    from rar_zoom_gas_rotation import bend_budget, M_PER_KPC

    w = design(r[idx], [row], balance=True)[0]
    native = data["base"]["native"][idx]
    samples = [rings[i] for i in idx]
    v = np.array([g["mean_vphi_km_s"] for g in samples], float)
    gravity = np.array([g["gravity_v2_km2_s2"] for g in samples], float)
    if not np.isfinite([v,gravity]).all():
        raise ValueError("Nonfinite gas measurements")
    if np.any(gravity <= 0):
        return dict(status="nonpositive_gravity")
    if not (np.all(v > 0) or np.all(v < 0)):
        return dict(status="zero_or_reversing_rotation")
    stream = v**2 * 1.e6 / (r[idx]*M_PER_KPC)
    shift = float(w @ np.log10(stream/native))
    budget = bend_budget([dict(gas=g,radius_physical_kpc=radius,inward_force_median_m_s2=m)
                          for g,radius,m in zip(samples,r[idx],native,strict=True)],w)
    for axis in ("vertical","radial"):
        flags = [g.get(axis+"_stencil_separate") for g in samples]
        budget[axis+"_stencils_separate"] = (
            False if False in flags else None if None in flags else True)
    if budget["status"] == "measured":
        np.testing.assert_allclose(budget["streaming_minus_median_dex"],shift,atol=1.e-12,rtol=0)
    comparisons = {}
    for key,fields in data.items():
        q, halo = fields["qumond"][idx], fields["halo"][idx]
        qh = float(w @ np.log10(q/halo))
        hn = float(w @ np.log10(halo/native))
        qn = float(w @ np.log10(q/native))
        qs = float(w @ np.log10(q/stream))
        np.testing.assert_allclose(qs,qh+hn-shift,atol=1.e-12,rtol=0)
        comparisons[key] = dict(qumond_minus_halo_dex=qh,halo_minus_native_dex=hn,
            qumond_minus_native_dex=qn,qumond_minus_streaming_dex=qs,
            sign_reversed=min(qn,qs)<-1.e-13 and max(qn,qs)>1.e-13)
    return dict(status="measured",weights=w.tolist(),streaming_minus_median_dex=shift,
                momentum_budget=budget,cases=comparisons)


def projected_profiles(report, r, *, dense=False):
    """Read only complete, aligned sets of first-harmonic profiles."""
    cases = report.get("octants",{})
    if not any("first_harmonic" in c.get(k,{}) for c in cases.values() for k in ("beam","slab")):
        return {}
    if dense and not any("all_angles" in c.get(k,{}).get("first_harmonic",{})
                         for c in cases.values() for k in ("beam","slab")):
        return {}
    stages = ["beam"]
    if any("slab" in c for c in cases.values()):
        stages.append("slab")
    out = {}
    for case in CASES:
        series = {}
        for stage in stages:
            profile = cases.get(case,{}).get(stage,{}).get("first_harmonic")
            if dense:
                profile = (profile or {}).get("all_angles")
                if not profile or profile["azimuth_count"] != len(report["cases"][case]["azimuths_rad"]):
                    raise ValueError("Unmatched projected angular grid")
            if not profile or not np.array_equal(profile["radii_kpc"],r):
                raise ValueError("Unmatched projected radii")
            if stage == "beam":
                series["point"] = profile["point_kms"]
            series[stage] = profile["convolved_kms"]
        for speeds in series.values():
            if any(len(speeds[k]) != len(r) for k in ("qumond","halo","native","gas")):
                raise ValueError("Invalid projected speed count")
        out[case] = series
    return out


LABELS = ("inner_up", "inner_down", "outer_up", "outer_down")


def bend_labels(lower, upper):
    # Signs of inner+outer and inner-outer identify the larger absolute residual.
    # The four cones meet at ties. Never resolve a tie by row ordering.
    result = []
    for lo, hi in zip(lower, upper, strict=True):
        plus, minus = np.where(lo > 1e-12, 1, np.where(hi < -1e-12, -1, 0))
        result.append({(1,1):LABELS[0], (-1,-1):LABELS[1],
                       (1,-1):LABELS[2], (-1,1):LABELS[3]}.get((plus,minus)))
    return result


def signed_location(inner, outer):
    """Unscaled pilot chords and exact fractional speed distance to a tie."""
    tests = np.array([[inner+outer, inner-outer]])
    label = bend_labels(tests,tests)[0]
    margin = float(np.min(abs(tests)))
    return dict(inner_outer_dex=[float(inner),float(outer)], dominant=label,
                fractional_speed_to_tie=float(np.tanh(np.log(10)*margin/8)) if label else 0.)


def stable_locations(projections):
    """Require agreement across all grids and supplied angular samplings at each stage."""
    samples = []
    for key in CASES:
        case = projections[key]
        samples.append(case["stages"])
        if "all_angles" in case:
            samples.append(case["all_angles"]["stages"])
    if len(samples) not in (len(CASES),2*len(CASES)) or any(set(s)!=set(samples[0]) for s in samples):
        raise ValueError("Incomplete projection comparison")
    result = {}
    for stage in samples[0]:
        result[stage] = {}
        for model in ("qumond","halo","native","gas"):
            items = [s[stage]["locations"].get(model) for s in samples]
            resolved = [item for item in items if item and item["dominant"]]
            common = len(resolved)==len(samples) and len({item["dominant"] for item in resolved})==1
            result[stage][model] = dict(
                dominant=resolved[0]["dominant"] if common else None,
                minimum_fractional_speed_to_tie=min(item["fractional_speed_to_tie"] for item in resolved)
                if common else None, resolved=len(resolved), total=len(samples))
    return result


def projected_bends(r,idx,row,series):
    """Use squared deprojected cosine amplitudes on fixed, baryon-selected rings."""
    w = design(r[idx],[row],balance=True)[0]
    raw = design(r[idx],[row])[0]
    stages = {}
    for stage,speeds in series.items():
        bends, rejected, locations = {}, {}, {}
        for model in ("qumond","halo","native","gas"):
            samples = [speeds[model][i] for i in idx]
            if None in samples:
                rejected[model] = "incomplete_aperture_or_force"
                continue
            v = np.asarray(samples,float)
            if not np.isfinite(v).all():
                raise ValueError("Nonfinite projected velocity")
            if not (np.all(v>0) or (model=="gas" and np.all(v<0))):
                rejected[model] = "zero_or_inconsistent_rotation"
                continue
            logs = 2*np.log10(abs(v))-np.log10(r[idx])
            bends[model] = float(w @ logs)
            locations[model] = signed_location(-raw[:3]@logs[:3],raw[3:]@logs[3:])
        gaps = {f"{a}_minus_{b}": bends[a]-bends[b] if a in bends and b in bends else None
                for a,b in (("qumond","halo"),("halo","native"),("gas","native"),("qumond","gas"))}
        stages[stage] = dict(bends_dex=bends,rejected=rejected,gaps_dex=gaps,locations=locations)
    shifts = {}
    for label,a,b in (("beam","beam","point"),("thickness","slab","beam")):
        if a in stages:
            before,after = stages[b]["gaps_dex"],stages[a]["gaps_dex"]
            shifts[label] = {k: None if None in (v,before[k]) else v-before[k] for k,v in after.items()}
    return dict(stages=stages,shifts_dex=shifts)


def paired_features(report, tolerance_dex, *, pilot=None):
    """Use all non-overlapping, same-stride windows passing the input tolerance."""
    if not np.isfinite(tolerance_dex) or tolerance_dex < 0:
        raise ValueError("Invalid baryonic match tolerance")
    cases, native = report["cases"], report["native"]
    r = np.asarray(cases["base"]["radii_kpc"], float)
    if (r.ndim != 1 or len(r) < 3 or not np.isfinite(r).all() or
            r[0] <= 0 or np.any(np.diff(r) <= 0)):
        raise ValueError("Invalid physical radii")

    def vector(x):
        a = np.asarray(x, float)
        if a.shape != r.shape or not np.isfinite(a).all():
            raise ValueError("Invalid ring series")
        return a

    projected = projected_profiles(report,r)
    dense = projected_profiles(report,r,dense=True)
    gas = native.get("midplane_gas")
    if gas is not None and (not np.array_equal(gas["radii_kpc"],r) or len(gas["rings"]) != len(r)):
        raise ValueError("Unmatched gas radii")
    width = vector(native["max_width_kpc"])
    hits = vector(native["center_hits"])
    if np.any(width <= 0) or np.any(hits < 0):
        raise ValueError("Invalid native cell data")
    support = {tuple(s["radii_kpc"]): s["disjoint_rings"] for s in native["support"]}
    leaves = native_leaf_sets(native,r,cases["base"]["azimuths_rad"])
    data = {}
    for key in CASES:
        case = cases[key]
        if not np.array_equal(case["radii_kpc"], r):
            raise ValueError("Unmatched radii")
        for name in ("disc_normal", "major", "azimuths_rad"):
            if not np.array_equal(case[name], cases["base"][name]):
                raise ValueError(f"Unmatched {name}")
        source, base = case["source"], cases["base"]["source"]
        for name in ("snapshot", "center_box", "physical_box_kpc", "scale_factor", "time_seconds"):
            if not np.array_equal(source[name], base[name]):
                raise ValueError(f"Unmatched {name}")
        if source["dark_component"] != "cdm":
            raise ValueError("Need a CDM cutout")
        if (source["mesh"] != base["mesh"]*(1 if key=="base" else 2) or
                source["level"] != base["level"]+int(key=="fine")):
            raise ValueError("Unexpected box or resolution change")
        data[key] = {m: vector(case["fields"][m]["median_m_s2"])
                     for m in ("baryon", "qumond", "halo")}
        data[key]["native"] = vector(native["median_m_s2"])

    sampling = sampled_mesh_limits(cases["base"])
    interpolation = {key: interpolation_audit(cases[key]) for key in CASES}
    if "wide_fine" in report:
        interpolation["wide_fine"] = interpolation_audit(report["wide_fine"])
    rectangle = fourth_case(report,data,r) if "wide_fine" in report else None
    split_cases = {key:cases[key] for key in CASES}
    if rectangle is not None:
        split_cases["wide_fine"] = report["wide_fine"]
    has_split = any("field_split" in case for case in split_cases.values())
    counts = dict(candidates=0, nonpositive_center=0, outside_tolerance=0,
                  matched=0, unsupported_force=0, native_support_certified=0)
    if pilot is not None:
        from ngc2403_cpu512_radial_holdout import M_PER_KPC
        labels = pilot_labels(pilot, r)
        speed2 = {k: fields["baryon"]*r*(M_PER_KPC/1.e6) for k,fields in data.items()}
        counts.update(outside_pilot_windows=0, mixed_tracer=0)
    rows = []
    for stride in STRIDES:
        indices, weights = contrast_weights(np.log10(r), stride)
        for (a, wa), (b, wb) in combinations(zip(indices, weights, strict=True), 2):
            if a[-1] >= b[0]:
                continue
            counts["candidates"] += 1
            if pilot is not None:
                if not all(pilot_window(r, v2, idx) for v2 in speed2.values() for idx in (a,b)):
                    counts["outside_pilot_windows"] += 1
                    continue
                if not np.all(labels[a[0]:b[-1]+1] == labels[a[0]]):
                    counts["mixed_tracer"] += 1
                    continue
            centers = [a[1], b[1]]
            bar = np.array([fields["baryon"][centers] for fields in data.values()])
            if np.any(bar <= 0):
                counts["nonpositive_center"] += 1
                continue
            offsets = np.diff(np.log10(bar), axis=1).ravel()
            if np.max(abs(offsets)) > tolerance_dex + 1.e-14:
                counts["outside_tolerance"] += 1
                continue
            counts["matched"] += 1
            idx = np.r_[a,b]
            # A shared cubic leaf would need its diagonal to span both radii.
            # Failure of this sufficient bound leaves overlap unknown.
            separated = (r[b[0]]-r[a[-1]] >
                         np.sqrt(3.)*min(width[a].max(), width[b].max()))
            shared = None
            if leaves is not None:
                left,right = (set().union(*(leaves[i] for i in triplet)) for triplet in (a,b))
                shared = len(left & right)
            separate_windows = separated if shared is None else shared == 0
            certified = bool(separate_windows and not hits[idx].any() and
                             all(support[tuple(r[i])] for i in (a,b)))
            counts["native_support_certified"] += int(certified)
            row = dict(stride=stride, inner_kpc=r[a].tolist(), outer_kpc=r[b].tolist(),
                       center_gbar_m_s2=bar.tolist(), outer_minus_inner_log_gbar_dex=offsets.tolist(),
                       native_shared_leaves_between_windows=shared,
                       native_diagonal_bound_sufficient=bool(separated),
                       native_support_certified=certified)
            row["sampled_mesh"] = sampling(idx)
            row["force_interpolation"] = {k: evaluate(idx) for k,evaluate in interpolation.items() if k in CASES}
            row["mesh_limits"] = radial_mesh_limits(r[idx],cases["base"]["source"]["physical_box_kpc"])
            if pilot is not None:
                row["tracer"] = str(labels[a[0]])
                row["minimum_baryon_speed_kms"] = {k: float(np.sqrt(min(v[idx]))) for k,v in speed2.items()}
            if "resolution_audit" in report:
                row["balanced_resolution_shifts"] = resolution_shifts(report,row,idx)
            if rectangle is not None:
                extra_bar = rectangle[3,0,centers]
                offset = float(np.diff(np.log10(extra_bar))[0]) if min(extra_bar)>0 else None
                box_check = dict(force_interpolation=interpolation["wide_fine"](idx),
                                 outer_minus_inner_log_gbar_dex=offset,
                                 matches=offset is not None and abs(offset)<=tolerance_dex+1.e-14,
                                 balanced=None)
                if pilot is not None:
                    speed_sq = rectangle[3,0]*r*(M_PER_KPC/1.e6)
                    box_check["passes_pilot_windows"] = all(pilot_window(r,speed_sq,t) for t in (a,b))
                if np.all(rectangle[:,:,idx]>0):
                    box_check["balanced"] = balanced_rectangle(r,row,idx,rectangle[:,:,idx],"halo")
                row["wide_fine"] = box_check
            if has_split:
                from rar_zoom_field_split import bend_split
                row["field_split"] = bend_split(split_cases,"halo",r,row,idx)
            rows.append(row)
            bad = [key+"/"+name for key, fields in data.items() for name, g in fields.items()
                   if np.any(g[idx] <= 0)]
            if bad:
                row.update(status="nonpositive_force", unsupported=bad)
                counts["unsupported_force"] += 1
                continue
            gaps, values = [], {}
            for key, fields in data.items():
                logs = {name: np.log10(g[idx]) for name, g in fields.items()}
                logs["empirical"] = empirical_log_g(fields["baryon"][idx])
                inner = {name: float(wa @ g[:3]) for name, g in logs.items()}
                outer = {name: float(wb @ g[3:]) for name, g in logs.items()}
                delta = {name: outer[name]-inner[name] for name in logs}
                difference = {name: delta["qumond"]-delta[name] for name in ("halo", "native")}
                gaps.extend(difference.values())
                # A two-ring sign test, separate from the six-ring curvature contrast.
                center = {name: float(g[4]-g[1]) for name, g in logs.items()}
                excess = {name: float((g[centers[1]]-fields["baryon"][centers[1]]) -
                                      (g[centers[0]]-fields["baryon"][centers[0]]))
                          for name,g in fields.items() if name != "baryon"}
                values[key] = dict(center_outer_minus_inner_dex=center,
                                   center_excess_outer_minus_inner_m_s2=excess,
                                   inner_dex=inner, outer_dex=outer,
                                   locations={m:signed_location(inner[m],outer[m]) for m in inner},
                                   outer_minus_inner_dex=delta, qumond_minus_control_dex=difference)
            row.update(status="measured", contrasts=values, min_abs_gap_dex=min(map(abs, gaps)),
                       same_nonzero_gap_sign=min(gaps)>1.e-13 or max(gaps)<-1.e-13)
            if projected:
                row["balanced_projection"] = {key:projected_bends(r,idx,row,series)
                                              for key,series in projected.items()}
                for key,series in dense.items():
                    comparison = row["balanced_projection"][key]
                    full = projected_bends(r,idx,row,series)
                    comparison["all_angles"] = full
                    changes, flips = {}, {}
                    for stage,details in full["stages"].items():
                        sparse = comparison["stages"][stage]["gaps_dex"]
                        changes[stage] = {
                            k: None if None in (v,sparse[k]) else v-sparse[k]
                            for k,v in details["gaps_dex"].items()}
                        flips[stage] = {
                            k: None if None in (v,sparse[k]) or min(abs(v),abs(sparse[k]))<=1.e-13
                            else (v>0) != (sparse[k]>0)
                            for k,v in details["gaps_dex"].items()}
                    comparison["all_minus_octants_dex"] = changes
                    comparison["angular_sign_reversal"] = flips
                row["stable_projected_locations"] = stable_locations(row["balanced_projection"])
            if gas is not None:
                row["balanced_gas"] = balanced_gas(r,idx,row,gas["rings"],data)
    result = dict(tolerance_dex=float(tolerance_dex), case_order=list(CASES), counts=counts,
                pairs=rows, scope="Force contrasts only. Pairs may reuse rings across rows.")


    if gas is not None:
        result["scope"] = ("Force contrasts and intrinsic CDM gas streaming. Pairs may reuse rings "
                           "across rows. No QUMOND gas evolution or projected HI velocities.")
    if projected:
        result["scope"] += " Projected first harmonics use density-weighted gas as a tracer proxy."
    if "resolution_audit" in report:
        census = report["resolution_audit"]["census"]
        result["finest_cdm_inside_r200c"] = census["apertures"][0]["finest_cdm_count"]
        result["finest_cdm_target_met_inside_r200c"] = census["finest_cdm_target_met_inside_r200c"]
    if pilot is not None:
        result["pilot_selection"] = dict(radii_kpc=r.tolist(), tracers=labels.tolist(),
                                         min_radius_kpc=1., min_baryon_speed_kms=10.,
                                         span_kpc=[.5,4.], require_single_tracer=True)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cutout", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--tolerance-dex", type=float, required=True)
    parser.add_argument("--pilot-tracers", type=Path)
    args = parser.parse_args()
    blob = args.cutout.read_bytes()
    plan = args.pilot_tracers.read_bytes() if args.pilot_tracers else None
    parsed = json.loads(plan) if plan is not None else None
    if plan is not None and not isinstance(parsed,dict):
        raise ValueError("Pilot plan must be a JSON object")
    result = paired_features(json.loads(blob), args.tolerance_dex,
                             pilot=parsed)
    if plan is not None:
        result["pilot_sha256"] = hashlib.sha256(plan).hexdigest()
    result["input_sha256"] = hashlib.sha256(blob).hexdigest()
    text = json.dumps(result, indent=2, allow_nan=False)
    with args.output.open("x") as stream:
        stream.write(text+"\n")
