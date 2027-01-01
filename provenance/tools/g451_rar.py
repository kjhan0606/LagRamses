"""Stellar-frame RAR diagnostics at common proper radii in two evolved outputs."""
import argparse
import json
import math
from pathlib import Path

import h5py
import numpy as np

from ramses_snapshot_units import M_PER_KPC, expansion_kinematics, proper_radial_moments
from rar_zoom_matched_rar import empirical_log_g, lcdm_source_steps
from rar_zoom_ring_forces import measure
from zoom_stellar_groups import measure as catalogue

MESHES = ("base", "fine", "wide")
CHANNELS = {"gravity":"gravity_residual_dex", "rotation":"gas_rotation_residual_dex"}
VERTICAL_HALF_HEIGHTS_KPC = (0.25, 0.5)
FIXED_SOURCE_SCOPE = (
    "Fixed-source QUMOND uses gas, stars and sinks in periodic cutouts with zero imposed external "
    "acceleration. Each model uses its own stellar frame and gas-plus-stars empirical reference. "
    "The Lambda CDM cutouts also give Newtonian forces with and without CDM."
)


def inventory(path, model, link, count):
    with h5py.File(path) as f:
        h = f["header"].attrs
        a, h0, box, om, ob = [h[k].item() for k in ("aexp","h0","boxlen_ini","omega_m","omega_b")]
        hubble, background = expansion_kinematics(a, h0, om, h["omega_l"].item(), h["omega_k"].item())
        enabled = np.asarray(h.get("qumond_force_enabled",0)).item()
        if not (0 < ob <= om*(1+1e-6) and enabled == int(model=="q")):
            raise ValueError("Unexpected baryon fraction or gravity flag")
        if model=="q" and h["qumond_source_generation"].item()!=h["nstep_coarse"].item():
            raise ValueError("Stale QUMOND force")
        p = f["particles"]
        dark = 0
        for start in range(0, p["ptypep"].size, 262144):
            species = p["ptypep"][start:start+262144]
            if not np.isin(species,[0,1,2]).all():
                raise ValueError("Unknown particle family")
            dark += int((species==0).sum())
        if ((model=="l") != (dark>0) or
                (model=="q") != math.isclose(om,ob,rel_tol=1e-6)):
            raise ValueError("Wrong matter content for selected model")
    cat = catalogue(path, link, count, kinematics=True)
    cat.update(snapshot=str(path.resolve()),cdm_records=dark,omega_b=ob,omega_m=om,
               h0=h0,box_mpc_h=box,hubble_kms_per_kpc=hubble,background_inward_m_s2_per_kpc=background)
    return cat


def reduce_ring(rows, dx, hubble_kms_per_kpc, background_inward_m_s2_per_kpc):
    r = rows["base"]
    gas = r["gas"]
    radius = r["radius_physical_kpc"]
    flags = set()
    for name,row in rows.items():
        if (row["gas"]!=gas or row["radius_physical_kpc"]!=radius or
                row["inward_force_median_m_s2"]!=r["inward_force_median_m_s2"]):
            raise ValueError("Native force, gas or sample changed across baryon solves")
        flags.update(row["rar_gas_stars"]["flags"])
    if radius < 2*max(dx,r["cell_width_physical_min_median_max_kpc"][-1]):
        flags.add("fewer_than_two_cells_per_radius")
    expansion = hubble_kms_per_kpc * radius
    proper_mean, proper_rms = proper_radial_moments(gas["mean_vr_km_s"], gas["rms_vr_km_s"], expansion)
    sigma_phi = math.sqrt(gas["variance_vphi_km2_s2"])
    if abs(gas["mean_vphi_km_s"]) <= max(proper_rms, sigma_phi):
        flags.add("azimuthal_streaming_not_dominant")
    values = {k:{name:row["rar_gas_stars"][col] for name,row in rows.items()}
              for k,col in CHANNELS.items()}
    if any(v is None or not math.isfinite(v) for d in values.values() for v in d.values()):
        flags.add("incomplete_residuals")
    gbar = {k:v["newtonian_gas_stars_inward_median_m_s2"] for k,v in rows.items()}
    fixed = {k:v["fixed_source_qumond_inward_median_m_s2"] for k,v in rows.items()}
    def residuals(accelerations):
        return {k: float(np.log10(g) - empirical_log_g(gbar[k]))
                if g > 0 and gbar[k] > 0 and not rows[k]["azimuths_in_center_leaf"] else None
                for k, g in accelerations.items()}

    peculiar = r["inward_force_median_m_s2"]
    background = radius * background_inward_m_s2_per_kpc
    relative = peculiar + background
    values["relative_gravity"] = residuals(dict.fromkeys(rows, relative))
    result = dict(
        radius_kpc=radius, vphi_kms=gas["mean_vphi_km_s"], vc_kms=r["force_equivalent_speed_km_s"],
        vc_relative_kms=math.sqrt(radius * M_PER_KPC * relative) / 1000. if relative > 0 else None,
        vr_rms_kms=proper_rms, vr_mean_proper_kms=proper_mean, hubble_speed_kms=expansion,
        vr_rms_peculiar_kms=gas["rms_vr_km_s"], vr_mean_peculiar_kms=gas["mean_vr_km_s"],
        sigma_phi_kms=sigma_phi,
        native_leaves=r["distinct_leaf_cells"], g_grav=peculiar,
        largest_cell_proper_kpc=r["cell_width_physical_min_median_max_kpc"][-1],
        azimuths_in_center_leaf=r["azimuths_in_center_leaf"],
        g_grav_relative_m_s2=relative, background_inward_m_s2=background,
        g_rot=r["gas_rotation_acceleration_m_s2"], g_bar=gbar,
        g_sink={k:v["newtonian_sink_inward_median_m_s2"] for k,v in rows.items()},
        fixed_source_newtonian_baryon_acceleration_m_s2={
            k:v["newtonian_baryon_inward_median_m_s2"] for k,v in rows.items()},
        fixed_source_qumond_acceleration_m_s2=fixed, fixed_source_qumond_residual_dex=residuals(fixed),
        residuals_dex=values, flags=sorted(flags),
    )
    if "newtonian_total_inward_median_m_s2" in r:
        result["fixed_source_newtonian_total_acceleration_m_s2"] = {
            k:v["newtonian_total_inward_median_m_s2"] for k,v in rows.items()}
    if "gas_tracer" in gas:
        result["gas_tracer"] = gas["gas_tracer"]
    return result


def radial_momentum_terms(ring, stencil):
    """Report the sampled Euler terms in squared-speed units."""
    gas = ring["gas"]
    remaining = gas["remaining_after_thermal_and_azimuthal_variance_km2_s2"]
    radial_flux = gas["radial_flux_term_km2_s2"]
    # The remainder includes vertical transport and time dependence.
    return dict(radial_velocity_frame="peculiar",
                density_weighted_gravity_v2_km2_s2=gas["gravity_v2_km2_s2"],
                streaming_v2_km2_s2=gas["mean_vphi_km_s"]**2,
                azimuthal_variance_km2_s2=gas["variance_vphi_km2_s2"],
                thermal_support_km2_s2=gas["thermal_support_km2_s2"],
                radial_momentum_flux_km2_s2=radial_flux,
                gravity_minus_midplane_terms_km2_s2=(
                    None if remaining is None else remaining - radial_flux),
                radial_stencil=stencil)


def add_vertical_momentum(path, rings, centre, motion, angles):
    """Sample the vertical transport of radial momentum at two proper spacings."""
    radii = [ring["radius_kpc"] for ring in rings]
    count = len(radii)
    for ring in rings:
        ring["radial_momentum"]["vertical_samples"] = []
    for half_height in VERTICAL_HALF_HEIGHTS_KPC:
        sampled = measure(path, radii, [-half_height, 0., half_height], centre,
                          motion["spin_axis"], angles, ideal_gas_systemic_kms=motion["bulk_velocity_kms"])
        planes = sampled["rings"]
        lower, midplane, upper = planes[:count], planes[count:2*count], planes[2*count:]
        for ring, below, sample, above in zip(rings, lower, midplane, upper, strict=True):
            gas, budget = sample["gas"], ring["radial_momentum"]
            if (sample["height_physical_kpc"] != 0. or sample["radius_physical_kpc"] != ring["radius_kpc"]
                    or gas["mean_vphi_km_s"] != ring["vphi_kms"]
                    or gas["gravity_v2_km2_s2"] != budget["density_weighted_gravity_v2_km2_s2"]):
                raise ValueError("The vertical sampling must use the same midplane as the rotation curve")
            distinct = gas["vertical_stencil"]["azimuths_with_three_distinct_leaves"]
            centre_hit = any(row["azimuths_in_center_leaf"] for row in (below, sample, above))
            vertical = gas["vertical_flux_term_km2_s2"] if distinct == angles and not centre_hit else None
            radial = budget["radial_stencil"]
            remainder = budget["gravity_minus_midplane_terms_km2_s2"]
            if (vertical is not None and remainder is not None and radial
                    and radial["disjoint_rings"] and not radial["overlaps_centre_cell"]):
                remainder -= vertical
            else:
                remainder = None
            budget["vertical_samples"].append(dict(
                half_height_proper_kpc=half_height, azimuths=angles,
                azimuths_with_three_distinct_leaves=distinct, overlaps_centre_cell=centre_hit,
                vertical_flux_term_km2_s2=vertical, gravity_minus_spatial_terms_km2_s2=remainder))


def profile(path, cat, group_id, radii, level, size, angles, *, tracer_density_index=None,
            include_vertical_momentum=True):
    hubble = cat["hubble_kms_per_kpc"]
    background = cat["background_inward_m_s2_per_kpc"]
    report = dict(snapshot=cat["snapshot"],stars=cat["positive_mass_stars"],
                  cdm_records=cat["cdm_records"],associations=len(cat["groups"]),rings=[],
                  radial_velocity_frame="proper",hubble_kms_per_kpc=hubble,
                  background_inward_m_s2_per_kpc=background)
    if group_id is None:
        report["status"] = ("no_stars" if not report["stars"] else
                            "no_association" if not cat["groups"] else "select_stellar_association")
        report["available_ids"] = [g["first_star_id"] for g in cat["groups"]]
        return report
    selected = [g for g in cat["groups"] if g["first_star_id"]==group_id]
    if len(selected)!=1:
        raise ValueError("Stellar association is absent or ambiguous")
    group, = selected
    report["group"] = group
    motion = group["kinematics"]
    if not motion or motion["spin_axis"] is None or group["centre_box"] is None:
        return dict(report,status="no_stellar_frame")
    grids = [(level,size),(level+1,2*size),(level,2*size)]
    data = {name:measure(path,radii,[0.],group["centre_box"],motion["spin_axis"],angles,
                         ideal_gas_systemic_kms=motion["bulk_velocity_kms"],
                         baryon_grid=grid,baryon_anchor_level=level,fixed_source_qumond=True,
                         fixed_source_cdm=cat["cdm_records"] > 0,tracer_density_index=tracer_density_index)
            for name,grid in zip(MESHES,grids,strict=True)}
    sources = {name:value["baryon_source"] for name,value in data.items()}
    coarse,fine = sources["base"],sources["fine"]
    if np.any(2*np.array(coarse["start"])!=fine["start"]):
        raise ValueError("Fine cutout moved")
    for key,mass in coarse["mass_msun"].items():
        if not math.isclose(mass,fine["mass_msun"][key],rel_tol=1e-9):
            raise ValueError("Mesh change altered source mass")
    report.update(status="stellar_frame",sources=sources)
    base_rings = data["base"]["rings"]
    support = {tuple(stencil["radii_kpc"]): stencil for stencil in data["base"]["radial_support"]}
    for index, rows in enumerate(zip(*(data[k]["rings"] for k in MESHES), strict=True)):
        ring = reduce_ring(dict(zip(MESHES, rows, strict=True)), coarse["cell_kpc"], hubble, background)
        neighbours = slice(max(0, index - 1), index + 2)
        stencil = support.get(tuple(radii[neighbours]))
        if stencil is not None:
            centre_hit = any(row["azimuths_in_center_leaf"] for row in base_rings[neighbours])
            stencil = dict(stencil, overlaps_centre_cell=centre_hit)
        ring["radial_momentum"] = radial_momentum_terms(base_rings[index], stencil)
        report["rings"].append(ring)
    if include_vertical_momentum:
        add_vertical_momentum(path, report["rings"], group["centre_box"], motion, angles)
    return report


def gravity_decomposition(left, right):
    """Group the native RAR residual difference using the two fixed-source QUMOND solves."""
    terms = {}
    for mesh in MESHES:
        fixed_l, fixed_q = (row["fixed_source_qumond_residual_dex"][mesh] for row in (left, right))
        if fixed_l is None or fixed_q is None:
            continue
        native_l, native_q = (row["residuals_dex"]["gravity"][mesh] for row in (left, right))
        terms[mesh] = dict(fixed_lcdm_baryons=fixed_l-native_l,
                           different_realized_baryons=fixed_q-fixed_l,
                           native_qumond_minus_fixed_source=native_q-fixed_q,
                           native_difference=native_q-native_l)
    return terms


def lcdm_cutout_path(ring):
    """Report the cutout, halo removal and gravity-law steps at the same radius."""
    terms = {}
    for mesh in MESHES:
        acceleration = np.array([ring["g_grav"], *(
            ring.get(f"fixed_source_{kind}_acceleration_m_s2", {}).get(mesh)
            for kind in ("newtonian_total", "newtonian_baryon", "qumond"))], dtype=float)
        if np.isfinite(acceleration).all() and np.all(acceleration > 0):
            terms[mesh] = lcdm_source_steps(*np.log10(acceleration))
    return terms


def common_rings(output):
    """Compare the residuals across grids at common unflagged radii."""
    common = []
    if all(output[m]["rings"] for m in output):
        for l,q in zip(output["l"]["rings"],output["q"]["rings"],strict=True):
            if l["radius_kpc"]!=q["radius_kpc"]:
                raise ValueError("Inconsistent proper radii")
            if l["flags"] or q["flags"]:
                continue
            diff = {}
            keys = list(CHANNELS)
            relative = [row["residuals_dex"].get("relative_gravity") for row in (l, q)]
            if all(values and all(v is not None for v in values.values()) for values in relative):
                keys.append("relative_gravity")
            for k in keys:
                left,right = l["residuals_dex"][k],q["residuals_dex"][k]
                shifts = [x-y for x in right.values() for y in left.values()]
                diff[k] = dict(fine=right["fine"]-left["fine"],min=min(shifts),max=max(shifts))
            common.append(dict(radius_kpc=l["radius_kpc"],q_minus_l_dex=diff,
                               gravity_decomposition_dex=gravity_decomposition(l,q),
                               lcdm_cutout_path_dex=lcdm_cutout_path(l)))
    return common


def pair(paths, ids, radii, *, link, count, level, size, angles=64):
    if len(radii)<3 or not np.all(np.isfinite(radii)) or min(radii)<=0 or not np.all(np.diff(radii)>0):
        raise ValueError("Require at least three increasing positive radii")
    if not 1<=level<=21 or size<8 or size%2 or size*2>2**level:
        raise ValueError("Invalid nested source grids")
    cats = {m:inventory(paths[m],m,link,count) for m in ("l","q")}
    for key in ("scale_factor","h0","box_mpc_h","omega_b","physical_box_kpc"):
        if not math.isclose(cats["l"][key],cats["q"][key],rel_tol=1e-7):
            raise ValueError("Unmatched "+key)
    output = {m:profile(paths[m],cats[m],ids[m],radii,level,size,angles) for m in cats}
    return dict(aexp=cats["l"]["scale_factor"],radii_kpc=list(radii),link_kpc=link,min_stars=count,
                azimuths=angles,models=output,common_streaming_rings=common_rings(output),
                fixed_source_scope=FIXED_SOURCE_SCOPE,
                scope="Independent associations. No descendant match or disc certification. Accelerations in m/s^2.")


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    for m in ("l","q"):
        cli.add_argument("--"+m,type=Path,required=True)
        cli.add_argument("--"+m+"-id",type=int)
    cli.add_argument("--radii",type=float,nargs="+",required=True)
    cli.add_argument("--grid",type=int,nargs=2,required=True)
    cli.add_argument("--link",type=float,required=True)
    cli.add_argument("--min-stars",type=int,required=True)
    args = cli.parse_args()
    result = pair(dict(l=args.l,q=args.q),dict(l=args.l_id,q=args.q_id),args.radii,
                  link=args.link,count=args.min_stars,level=args.grid[0],size=args.grid[1])
    print(json.dumps(result,indent=2,allow_nan=False))


if __name__=="__main__":
    main()
