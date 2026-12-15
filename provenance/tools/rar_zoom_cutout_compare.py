"""Test force reconstruction against native AMR and two aligned FFT cutouts."""
import argparse
import json
from pathlib import Path

import h5py
import numpy as np

from ngc2403_radial_contrast import STRIDES, contrast_weights
from rar_zoom_spherical import nesting_ranges
from rar_zoom_ring_forces import leaf_forces, radial_support
from rar_zoom_source import M_PER_KPC, extract, forces, polar_total


def nesting_control(radii, positive_heights, fields):
    """Search for reversed equatorial and polar intercept order, allowing variable flattening."""
    r,z = np.meshgrid(np.asarray(radii,float),np.asarray(positive_heights,float))
    er = np.asarray([f["radial_mean_m_s2"] for f in fields.values()],float)
    ez = np.asarray([f["restoring_mean_m_s2"] for f in fields.values()],float)
    return nesting_ranges(r,z,er,ez)


def shape_control(radii, positive_heights, fields):
    """Minimum polar error for one potential axis ratio per radius across heights."""
    r = np.asarray(radii,float)[None,:]
    z = np.asarray(positive_heights,float)[:,None]
    if (r.size == 0 or z.size < 2 or not fields or not np.all(np.diff(z[:,0])>0)
            or not np.all(np.isfinite(r) & (r>0)) or not np.all(np.isfinite(z) & (z>0))):
        raise ValueError("Need positive radii and at least two distinct positive heights")
    shape = (len(fields),z.size,r.size)
    radial = np.array([v["radial_mean_m_s2"] for v in fields.values()],float)
    restoring = np.array([v["restoring_mean_m_s2"] for v in fields.values()],float)
    if radial.shape != shape or restoring.shape != shape or not np.isfinite([radial,restoring]).all():
        raise ValueError("Invalid force tables for potential shape")
    u = radial * (z/np.hypot(r,z))
    v = restoring * (r/np.hypot(r,z))

    def bounds(lo,hi,bottom,top):
        # At height i, |v-alpha*u| <= e for some values in the rectangle
        # iff (bottom-e)/hi <= alpha <= (top+e)/lo, with alpha=1/q^2.
        if np.min(lo)<=0 or np.min(bottom)<=0:
            return None
        pairs = (bottom[:,None]*lo[None,:]-hi[:,None]*top[None,:])/(hi[:,None]+lo[None,:])
        i,j = np.unravel_index(np.argmax(pairs),pairs.shape)
        error = max(0.,float(pairs[i,j]))
        lower = max(0.,float(np.max((bottom-error)/hi)))
        upper = float(np.min((top+error)/lo))
        return dict(min_peak_error_m_s2=error,
                    limiting_heights_kpc=[float(z[i,0]),float(z[j,0])] if error else None,
                    inverse_q_squared_range=[min(lower,upper),max(lower,upper)])

    rows = []
    for k,radius in enumerate(r[0]):
        x,y = u[:,:,k],v[:,:,k]
        trials = {}
        for name,a,b in zip(fields,x,y,strict=True):
            fit = bounds(a,a,b,b)
            if fit is not None:
                fit["q_by_height"] = np.sqrt(a/b).tolist()
            trials[name] = fit
        envelope = bounds(x.min(axis=0),x.max(axis=0),y.min(axis=0),y.max(axis=0))
        rows.append(dict(radius_kpc=float(radius),by_reconstruction=trials,
                         independent_component_envelope=envelope))
    return rows


def mirror_support(cells, center, box):
    """Check leaf identity across all azimuths at fixed radius and absolute height."""
    mid = len(cells)//2
    rows = []
    for j in range(1,mid+1):
        rings = []
        for below,plane,above in zip(cells[mid-j],cells[mid],cells[mid+j]):
            bottom,zero,top = (set(map(tuple,ids)) for ids in (below,plane,above))
            overlap = bottom & top
            shared = (bottom | top) & zero
            hit = tuple(center) in (bottom | zero | top)
            level = min(ids[:,0].min() for ids in (below,plane,above))
            rings.append(dict(shared_face_leaves=len(overlap),shared_midplane_leaves=len(shared),
                              same_leaf_azimuths=int(np.all(below==above,axis=1).sum()),
                              distinct_face_leaves=[len(bottom),len(top)],center_hit=hit,
                              max_width_kpc=float(box/2.**level),
                              separate_planes_and_center=not (overlap or shared or hit)))
        rows.append(rings)
    return rows


def ring_leaf_labels(cells, center):
    """Use a single label space across radii and angles. Reserve zero for the central leaf."""
    distinct, inverse = np.unique(cells.reshape(-1,2),axis=0,return_inverse=True)
    labels = np.arange(1,len(distinct)+1)
    labels[np.all(distinct == center,axis=1)] = 0
    return labels[inverse].reshape(cells.shape[:2]).tolist()


def native(report, view=None, beam_data=None, heights=(0.,), slab=None):
    meta = report["source"]
    r = np.asarray(report["radii_kpc"])
    phi = np.asarray(report["azimuths_rad"])[:, None]
    x, z = np.asarray(report["major"]), np.asarray(report["disc_normal"])
    radial = np.cos(phi)*x + np.sin(phi)*np.cross(z, x)
    center = np.asarray(meta["center_box"])
    box = meta["physical_box_kpc"]
    pos = (center + r[:, None, None]*radial/box) % 1
    planes = (pos[None]+np.asarray(heights)[:,None,None,None]*z/box)%1
    mid = len(heights)//2
    middle = slice(1+mid*len(r)*len(phi),1+(mid+1)*len(r)*len(phi))
    points = np.vstack([center, np.minimum(planes, np.nextafter(1., 0.)).reshape(-1, 3)])
    with h5py.File(meta["snapshot"], "r") as h:
        bounds = [int(np.asarray(h["header"].attrs[k]).item()) for k in ("levelmin", "nlevelmax")]
        levels, rows, acc = leaf_forces(h, points, *bounds)
        if view is not None:
            from rar_zoom_ring_forces import take_cells
            from rar_zoom_gas_rotation import read_gas, gas_rings
            index = np.asarray(view["indices"])
            sample_ids = mid*len(r)*len(phi)+np.arange(len(r)*len(phi)).reshape(len(r),-1)[index,::len(phi)//8].ravel()+1
            gas = read_gas(h,levels[1:],rows[1:],take_cells)
            rho,all_v,_,gamma = gas
            velocity = all_v[sample_ids-1]
    scale = box*M_PER_KPC/meta["time_seconds"]**2
    stack = -np.sum((acc[1:]-acc[0]).reshape(planes.shape)*radial, axis=-1)*scale
    inward = stack[mid]
    ids = np.column_stack([levels, rows])
    cells = ids[middle].reshape(len(r), len(phi), 2)
    result = dict(inward_m_s2=inward.tolist(), median_m_s2=np.median(inward, axis=1).tolist(),
                midplane_leaf_labels=ring_leaf_labels(cells,ids[0]),
                center_hits=np.all(cells == ids[0], axis=2).sum(axis=1).tolist(),
                distinct_leaves=[len(np.unique(c, axis=0)) for c in cells],
                max_width_kpc=(box/2.**cells[:, :, 0].min(axis=1)).tolist(),
                support=radial_support(cells[None], r, [0.]))
    if mid:
        down = -((acc[1:]-acc[0]).reshape(planes.shape)@z)*scale
        result["off_plane"] = dict(positive_heights_kpc=np.asarray(heights)[mid+1:].tolist(),
            total_polar_mean_m_s2=polar_total(r,heights,stack,down).tolist(),
            support=mirror_support(ids[1:].reshape(stack.shape+(2,)),ids[0],box))
    if view is not None:
        from rar_zoom_octants import gas_comparison
        unit = box*M_PER_KPC/meta["time_seconds"]/1000
        diagnostics = gas_rings(gas,unit,view["systemic_kms"],r,radial,np.cross(z,radial),z,
                                stack,heights=heights)
        result["midplane_gas"] = dict(radii_kpc=r.tolist(),heights_kpc=list(map(float,heights)),
            systemic_kms=view["systemic_kms"],rings=diagnostics[mid*len(r):(mid+1)*len(r)])
        windows = {tuple(s["radii_kpc"]): s["disjoint_rings"] for s in result["support"]}
        for j,g in enumerate(result["midplane_gas"]["rings"]):
            # Flux gradients use adjacent samples even for a wider bend stride.
            g["vertical_stencil_separate"] = (
                result["off_plane"]["support"][0][j]["separate_planes_and_center"] if mid else None)
            g["radial_stencil_separate"] = (
                bool(windows[tuple(r[j-1:j+2])] and not any(result["center_hits"][j-1:j+2]))
                if 0 < j < len(r)-1 else None)
        v = velocity.reshape(3,8,3)*unit-np.asarray(view["systemic_kms"])
        if beam_data is not None:
            inc = np.deg2rad(view["inclination_deg"])
            sight = np.cross(z,x)*np.sin(inc)+z*np.cos(inc)
            peculiar = (all_v*unit-np.asarray(view["systemic_kms"])).reshape(stack.shape+(3,))
            los = peculiar@sight
            cylindrical = np.stack([np.sum(peculiar*radial,axis=-1),
                                    np.sum(peculiar*np.cross(z,radial),axis=-1),
                                    peculiar@z],axis=-1)
            rho,los = rho.reshape(stack.shape),los.reshape(stack.shape)
            beam_data.update(density=rho[mid],los=los[mid],cells=cells,cylindrical=cylindrical[mid])
            if slab is not None:
                slab.update(density=rho,los=los,cells=ids[1:].reshape(stack.shape+(2,)),
                            heights=heights,native=stack,cylindrical=cylindrical)
        step = len(phi)//8
        result["octants"] = gas_comparison(r[index],view["inclination_deg"],v,radial[::step],z,
                                           inward[index,::step],cells[index,::step],ids[0])
        result["octants"].update(view=view,velocity_unit_kms=unit,gamma=gamma)
    return result


def bends(radii, parent, cases):
    r = np.asarray(radii)
    support = {tuple(s["radii_kpc"]): s for s in parent["support"]}
    hits = np.asarray(parent["center_hits"])
    for stride in STRIDES:
        indices, weights = contrast_weights(np.log10(r), stride)
        for idx, w in zip(indices, weights):
            def contrast(field):
                g = np.asarray(field["median_m_s2"])[idx]
                return float(w @ np.log10(g)) if np.all(g > 0) else None

            stored = contrast(parent)
            values, signs = {}, []
            for key, case in cases.items():
                c = {k: contrast(v) for k, v in case["fields"].items()}
                q, h = c["qumond"], c["halo"]
                c["gap"] = None if None in (q, h) else q-h
                c["gap_native"] = None if None in (q, stored) else q-stored
                c["halo_minus_native"] = None if None in (h, stored) else h-stored
                signs.extend([c["gap"], c["gap_native"]])
                values[key] = c
            def shift(key):
                a, b = values[key]["gap"], values["base"]["gap"]
                return None if None in (a, b) else a-b
            triple = r[idx].tolist()
            disjoint = support[tuple(triple)]["disjoint_rings"] and not hits[idx].any()
            same = None if None in signs else bool(min(signs)>0 or max(signs)<0)
            margin = None if None in signs else min(map(abs, signs))
            yield dict(min_abs_gap_dex=margin, radii_kpc=triple, stride=stride, native_dex=stored, contrasts_dex=values,
                       larger_box_shift_dex=shift("wide"), finer_pitch_shift_dex=shift("fine"),
                       disjoint_native_rings_and_center=bool(disjoint), same_nonzero_gap_sign=same)


def resolution_audit(cases, census):
    """Keep halo counts, local contamination and single-snapshot force changes separate."""
    classes = census["cdm_initial_classes"]
    rows = census["science_sphere_apertures"]
    for case in cases.values():
        source = case["source"]
        for k in ("snapshot", "center_box", "scale_factor", "physical_box_kpc", "unit_source"):
            if source[k] != census[k]:
                raise ValueError("Mismatched particle and field metadata: "+k)
        for k in ("reader", "levels", "domain_counts", "mass_code"):
            if source["cdm_initial_classes"][k] != classes[k]:
                raise ValueError("Inconsistent initial CDM spectrum")
        if case["radii_kpc"] != [r["radius_physical_kpc"] for r in rows]:
            raise ValueError("Aperture and force radii differ")
    np.testing.assert_allclose(cases["base"]["source"]["cdm_initial_classes"]["cutout_coarse_msun"],
                               cases["fine"]["source"]["cdm_initial_classes"]["cutout_coarse_msun"],
                               rtol=1.e-11,atol=0)
    def shift(new, old):
        return float(np.log10(new)-np.log10(old)) if min(new,old)>0 else None
    rings = []
    for i, aperture in enumerate(rows):
        values = {}
        removal = {}
        for key,case in cases.items():
            fields = case["fields"]
            g = {m: fields[m]["median_m_s2"][i] for m in ("baryon","qumond","halo")}
            g["halo_without_coarse"] = case["coarse_cdm"]["baryons_plus_finest_cdm"]["median_m_s2"][i]
            if not np.isfinite(list(g.values())).all():
                raise ValueError("Nonfinite ring acceleration")
            values[key] = g
            removal[key] = shift(g["halo"],g["halo_without_coarse"])
        def delta(key):
            return {m:shift(v,values["base"][m]) for m,v in values[key].items()}
        rings.append(dict(**aperture,wide_minus_base_dex=delta("wide"),
                          fine_minus_base_dex=delta("fine"),full_minus_retained_log_force_dex=removal,
                          positive_baryon_force={key:g["baryon"]>0 for key,g in values.items()}))
    return dict(census=census,rings=rings,
                scope="Single-snapshot reconstruction sensitivity only. No evolution convergence test.")


def compare(snapshot, center, level, mesh, radii, normal, major, *, view=None, planned_view=None, force_heights=None,
            ic_reader=None, r200c_kpc=None, aexp=None, annulus_edges=None,
            half_height=None, birth_log=None, wide_fine=False, field_split=False):
    audit = (ic_reader, r200c_kpc, aexp)
    if any(x is None for x in audit) and not all(x is None for x in audit):
        raise ValueError("Specify IC reader, catalogue R200c and epoch together")
    annuli = annulus_edges is not None or half_height is not None or birth_log is not None
    if annuli:
        if ic_reader is None or half_height is None or annulus_edges is None:
            raise ValueError("Disc audit requires IC reader, annulus edges and half height")
        edges = np.asarray(annulus_edges,float)
        if (edges.shape != (len(radii)+1,) or not np.all(edges[:-1]<=radii)
                or not np.all(radii<edges[1:])):
            raise ValueError("Each force radius must lie in its own disc annulus")
    if mesh*2 > 2**level or level >= 22 or len(radii) < 3:
        raise ValueError("Need three rings and space for a double-width and a finer cutout")
    if planned_view is not None and (view is not None or "beam_cov_kpc2" not in planned_view):
        raise ValueError("Plan a beam without loading gas velocities")
    geometry = view if planned_view is None else planned_view
    azimuths = 64
    if geometry is not None:
        azimuths = geometry.get("azimuths",64)
        if type(azimuths) is not int or azimuths<8 or azimuths%8:
            raise ValueError("Need a positive multiple of eight azimuths")
        if (set(geometry)-{"beam_cov_kpc2","azimuths","heights_kpc"}!={"indices","inclination_deg","systemic_kms"} or len(geometry["indices"])!=3
                or any(type(i) is not int or not 0<=i<len(radii) for i in geometry["indices"])
                or np.any(np.diff(geometry["indices"])<=0) or not 0<geometry["inclination_deg"]<90
                or np.shape(geometry["systemic_kms"])!=(3,) or not np.isfinite(geometry["systemic_kms"]).all()):
            raise ValueError("Invalid gas viewing geometry")
    beam_data = {} if view is not None and "beam_cov_kpc2" in view else None
    heights = np.array([0.])
    slab = None
    if geometry is not None and "heights_kpc" in geometry:
        from rar_zoom_beam import slab_heights
        if "beam_cov_kpc2" not in geometry:
            raise ValueError("A finite slab requires a beam")
        heights = slab_heights(geometry["heights_kpc"])
        if view is not None:
            slab = {}
    if force_heights is not None:
        if geometry is not None:
            raise ValueError("Use heights_kpc in the gas view for slab comparisons")
        heights = np.asarray(force_heights,float)
    plan = None
    if geometry is not None and "beam_cov_kpc2" in geometry:
        from rar_zoom_beam import beam_coverage
        coverage = dict(beam=beam_coverage(radii,geometry).tolist())
        if "heights_kpc" in geometry:
            coverage["slab"] = beam_coverage(radii,geometry,heights).tolist()
        plan = dict(view=geometry,covered_indices=coverage)
    layers = {}
    before = snapshot.stat()
    if ic_reader is not None:
        from lcdm_zoom_halo_particles import initial_classes, inventory
        finest = initial_classes(ic_reader)[-1][-1]
        census = inventory(snapshot,center,r200c_kpc,aexp,finest,
                           science_radii_kpc=radii,ic_reader=ic_reader,
                           annulus_edges_kpc=annulus_edges,disc_normal=normal if annuli else None,
                           half_height_kpc=half_height,birth_log=birth_log)
    cases = {}
    for key, lev, n in (("base", level, mesh), ("wide", level, 2*mesh), ("fine", level+1, 2*mesh)):
        # Release both source cubes before constructing the next pair.
        layers[key] = {} if slab is not None else None
        b, d, meta, *extra = extract(snapshot, center, lev, n, anchor_level=level, ic_reader=ic_reader)
        report = forces(b,d,meta,radii,normal,major,azimuths,heights=heights,layers=layers[key],
                        coarse=extra[0] if extra else None,field_split=field_split)
        del b,d,extra
        if report["source"]["mass_msun"]["cdm"] <= 0:
            raise ValueError("No CDM in the reconstructed halo cutout")
        if key == "base":
            parent = native(report,view,beam_data,heights,slab)
            if slab is not None:
                native_stack = slab.pop("native")
        diff = np.asarray(report["fields"]["halo"]["inward_m_s2"])-parent["inward_m_s2"]
        report["halo_minus_native_m_s2"] = dict(rms=np.sqrt(np.mean(diff**2, axis=1)).tolist(),
                                               peak_abs=np.max(abs(diff), axis=1).tolist())
        cases[key] = report
    if wide_fine:
        # Keep the extra midplane check separate from the original three-case selection.
        b,d,meta = extract(snapshot,center,level+1,4*mesh,anchor_level=level)
        wide = cases["wide"]["source"]
        np.testing.assert_array_equal(np.asarray(wide["start"])*2,meta["start"])
        for family,mass in wide["mass_msun"].items():
            np.testing.assert_allclose(meta["mass_msun"][family],mass,rtol=1.e-11,atol=0.)
        fourth = forces(b,d,meta,radii,normal,major,azimuths,field_split=field_split)
        del b,d
    after = snapshot.stat()
    if (before.st_ino, before.st_size, before.st_mtime_ns) != (after.st_ino, after.st_size, after.st_mtime_ns):
        raise ValueError("Snapshot changed during extraction")
    base, fine = (cases[k]["source"] for k in ("base", "fine"))
    np.testing.assert_array_equal(np.asarray(base["start"])*2, fine["start"])
    for family, mass in base["mass_msun"].items():
        np.testing.assert_allclose(fine["mass_msun"][family], mass, rtol=1.e-11, atol=0)
    result = dict(cases=cases, native=parent, bends=list(bends(radii, parent, cases)))
    if wide_fine:
        result["wide_fine"] = fourth
    if plan is not None:
        result["projection_plan"] = plan
    if ic_reader is not None:
        result["resolution_audit"] = resolution_audit(cases,census)
    if len(heights)>1:
        gaps, stored, offsets = [], [], []
        native_polar = np.asarray(parent["off_plane"]["total_polar_mean_m_s2"])
        separate = np.array([[ring["separate_planes_and_center"] for ring in row]
                             for row in parent["off_plane"]["support"]])
        for case in cases.values():
            fields = case["polar_excess"]["fields"]
            gaps.append(np.asarray(fields["qumond"]["polar_mean_m_s2"])-fields["halo"]["polar_mean_m_s2"])
            stored.append(np.asarray(fields["qumond"]["total_polar_mean_m_s2"])-native_polar)
            offsets.append(np.asarray(fields["halo"]["total_polar_mean_m_s2"])-native_polar)
        gaps = np.stack(gaps)
        all_gaps = np.concatenate([gaps,stored])
        agree = (all_gaps.min(axis=0)>0)|(all_gaps.max(axis=0)<0)
        result["polar_gap"] = dict(positive_heights_kpc=heights[len(heights)//2+1:].tolist(),
            q_minus_halo_m_s2=dict(zip(cases,gaps.tolist())),
            q_minus_native_m_s2=dict(zip(cases,np.stack(stored).tolist())),
            halo_minus_native_m_s2=dict(zip(cases,np.stack(offsets).tolist())),
            all_six_same_sign=agree.tolist(),
            same_sign_and_separate_leaves=(agree & separate).tolist(),
            same_nonzero_sign=((gaps.min(axis=0)>0)|(gaps.max(axis=0)<0)).tolist(),
            min_abs_m_s2=np.min(abs(gaps),axis=0).tolist())
    if len(heights)>=5:
        positive = heights[len(heights)//2+1:]
        for label, diagnostic in (("potential_shape",shape_control),("spheroid_nesting",nesting_control)):
            result["polar_gap"][label] = {
                model: diagnostic(radii,positive,{
                    key:case["polar_excess"]["fields"][model] for key,case in cases.items()
                }) for model in ("qumond","halo")
            }
    if view is not None:
        from rar_zoom_octants import compare as compare_octants
        result["octants"] = {}
        native_gas = parent["octants"]
        for name, case in cases.items():
            row = compare_octants(case,view["inclination_deg"],view["indices"])
            relative = row["frames"]["relative"]
            # Q - gas = (Q - reconstructed CDM) + (CDM - native) - (gas - native).
            row.update(full_minus_native_kms=None,qumond_minus_gas_kms=None)
            if native_gas["gas_minus_native_kms"] is not None and relative["q_minus_full_kms"] is not None:
                offset = relative["full"]["bend_kms"]-native_gas["native_gravity"]["bend_kms"]
                gap = relative["qumond"]["bend_kms"]-native_gas["gas"]["total"]["bend_kms"]
                np.testing.assert_allclose(gap,relative["q_minus_full_kms"]+offset-native_gas["gas_minus_native_kms"],
                                           atol=1e-10,rtol=1e-12)
                row.update(full_minus_native_kms=offset,qumond_minus_gas_kms=gap)
            if beam_data is not None:
                from rar_zoom_beam import measure
                fields = {k:case["fields"][k]["inward_m_s2"] for k in ("qumond","halo")}
                fields["native"] = parent["inward_m_s2"]
                beam = measure(radii,case["azimuths_rad"],view,**beam_data,fields=fields)
                point,blur = relative["q_minus_full_kms"],beam["q_minus_full_kms"]
                beam["q_minus_full_shift_kms"] = None if None in (point,blur) else blur-point
                row["beam"] = beam
                if slab is not None:
                    layers[name]["native"] = native_stack
                    thick = measure(radii,case["azimuths_rad"],view,**slab,fields=layers[name])
                    for field in ("q_minus_full_kms","qumond_minus_gas_kms","gas_minus_native_kms"):
                        a,b = thick[field],beam[field]
                        thick["thickness_shift_"+field] = None if None in (a,b) else a-b
                    row["slab"] = thick
            result["octants"][name] = row
    return result


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("snapshot", type=Path)
    cli.add_argument("output", type=Path)
    for name in ("center", "normal", "major"):
        cli.add_argument("--"+name, type=float, nargs=3, required=True)
    cli.add_argument("--level", type=int, required=True)
    cli.add_argument("--mesh", type=int, required=True)
    cli.add_argument("--radii-kpc", type=float, nargs="+", required=True)
    cli.add_argument("--force-heights-kpc",type=float,nargs="+")
    cli.add_argument("--wide-fine",action="store_true",help="Add a midplane grid with 4*mesh cells per side")
    cli.add_argument("--field-split",action="store_true",help="Measure local and longitudinal force controls")
    cli.add_argument("--planned-view",type=Path,help="Use gas-view sampling and beam without velocities")
    cli.add_argument("--gas-view",type=Path,help="JSON with inclination_deg, indices and systemic_kms")
    cli.add_argument("--ic-reader",type=Path)
    cli.add_argument("--r200c-kpc",type=float)
    cli.add_argument("--aexp",type=float)
    cli.add_argument("--annulus-edges-kpc",type=float,nargs="+")
    cli.add_argument("--half-height-kpc",type=float)
    cli.add_argument("--birth-log",type=Path)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    data = compare(args.snapshot, args.center, args.level, args.mesh, args.radii_kpc, args.normal, args.major,
                   wide_fine=args.wide_fine,force_heights=args.force_heights_kpc,annulus_edges=args.annulus_edges_kpc,
                   half_height=args.half_height_kpc,birth_log=args.birth_log,field_split=args.field_split,
                   ic_reader=args.ic_reader,r200c_kpc=args.r200c_kpc,aexp=args.aexp,
                   planned_view=json.loads(args.planned_view.read_text()) if args.planned_view else None,
                   view=json.loads(args.gas_view.read_text()) if args.gas_view else None)
    payload = json.dumps(data, allow_nan=False, indent=2)
    with args.output.open("x") as stream:
        stream.write(payload)
