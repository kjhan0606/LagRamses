"""Few-mode subhorizon GRAFIC reader diagnostic, never a production realization."""

import argparse
import json
from pathlib import Path

import numpy as np

from check_grafic_zoom_reader import HEADER, record, read_header

SIZE = 32


def check_modes(rows,z,vectors,target,gas,wave):
    selected = [row for row in rows if row["z"]==z]
    if [tuple(row["vector"]) for row in selected]!=vectors:
        raise ValueError("Wrong transfer modes or epoch")
    for item,mode,k,b,w in zip(selected,vectors,target,gas,wave,strict=True):
        if item["status"]!="consistent":
            raise ValueError(f"Unresolved relative continuity at {mode}")
        if not {"gas_velocity","wave_velocity"} <= item.keys():
            raise ValueError("Missing individual velocity transfers")
        np.testing.assert_allclose([item["gas_velocity"],item["wave_velocity"]],[b,w],
                                   rtol=1.e-12,atol=0.,equal_nan=False)
        q = 2*np.pi*np.asarray(mode)/SIZE
        response = q@np.sin(q)/(q@q)
        np.testing.assert_allclose([item["k_Mpc_inv"],item["response"]],[k,response],rtol=1.e-13,atol=0.)
        np.testing.assert_allclose([item["gas_minus_wave_velocity"],item["centred_velocity"]],
                                   [b-w,response*(b-w)],rtol=1.e-12,atol=0.)
    return selected


def gravity_response(vector):
    """FFT seven-point Laplacian and fourth-order force per unit continuum amplitude."""
    q = 2*np.pi*np.asarray(vector, float)/SIZE
    gradient = (8*np.sin(q)-np.sin(2*q))/6
    lap = 4*np.sum(np.sin(q/2)**2)
    return np.linalg.norm(q)*gradient/lap


def gravity_budget(directory, z, vectors, target, modes, wb, wf, H):
    """All source terms are k² times potential per unit curvature, in inverse Mpc squared."""
    def select(name, species=None):
        rows = json.loads((directory/name).read_text())
        selected = [r for r in rows if r["z"] == z and r.get("species") == species]
        if [tuple(r["vector"]) for r in selected] != vectors:
            raise ValueError(f"Unmatched gravity modes in {name}")
        np.testing.assert_allclose([r["k_Mpc_inv"] for r in selected], target, rtol=1e-13, atol=0)
        return selected

    frames = select("density_frames.json")
    sources = select("gravity_sources.json")
    gas, wave = (select("coordinate_counts.json", label) for label in ("baryon", "fdm"))
    factor = -1.5*(100/299792.458)**2*(1+z)
    rows = []
    for i, vector in enumerate(vectors):
        b, w = modes["deltab"][i], modes["deltac"][i]
        np.testing.assert_allclose([frames[i]["synchronous_baryon"], frames[i]["synchronous_fdm"]],
                                   [b, w], rtol=1e-12, atol=1e-13)
        if any(row["status"] != "consistent" for row in (gas[i], wave[i])):
            raise ValueError(f"Unresolved absolute continuity at {vector}")
        # Recover dimensionless velocities from the actual signed sine coefficients.
        # Direct evolution is independent of transfer-table interpolation.
        ah = H/(1+z)
        np.testing.assert_allclose(frames[i]["k_over_Hconf"],target[i]*299792.458/ah,rtol=1.e-12,atol=0.)
        velocity_budget = {}
        for label,key,row in (("baryon","velb",gas[i]),("fdm","velc",wave[i])):
            staged_v = float(-modes[key][i]*target[i]/ah)
            direct_v = row["velocity"]
            growth = row["growth"]
            if not np.isfinite([staged_v,direct_v,growth]).all() or staged_v*direct_v <= 0:
                raise ValueError(f"Unresolved or reversed {label} velocity at {vector}")
            velocity_budget[label] = dict(direct=direct_v, interpolated=staged_v,
                                          interpolation_shift=staged_v-direct_v,
                                          direct_minus_count_growth=direct_v-growth,
                                          staged_minus_count_growth=staged_v-growth)
        s = sources[i]
        for name, key in (("synchronous", "matter_sync"), ("count", "matter_count")):
            expected = factor*(wb*gas[i][name] + wf*wave[i][name])
            np.testing.assert_allclose(s[key], expected, rtol=2e-6, atol=1e-18)
        direct, psi = s["matter_sync"], s["k2_psi"]
        staged = factor*(wb*b + wf*w)
        unit = np.asarray(vector)/np.linalg.norm(vector)
        response = gravity_response(vector)
        parallel = unit @ response
        rows.append(dict(vector=vector, k_Mpc_inv=float(target[i]), k2_psi=psi, velocity_budget=velocity_budget,
                         direct_sync=direct, interpolated_sync=staged,
                         direct_fields={label: {key: row[key] for key in
                                        ("synchronous","count","newtonian","volume_shift","velocity","growth")
                                        if key in row} for label,row in (("baryon",gas[i]),("fdm",wave[i]))},
                         direct_sync_minus_psi=direct-psi, interpolation_shift=staged-direct,
                         mesh_shift=staged*(parallel-1), longitudinal_minus_psi=staged*parallel-psi,
                         response_xyz=response.tolist(), transverse_xyz=(staged*(response-parallel*unit)).tolist()))
    return rows


def direct_pair(budget, density, wb, wf, z, H):
    """Keep velocities and phases identical between the two direct density conventions."""
    if density not in ("synchronous","count") or not budget:
        raise ValueError("Direct density requires a validated gravity export")
    modes = {key: [] for key in ("deltab","deltac","velb","velc")}
    forecast = []
    for row in budget:
        shifts = []
        scale = 1.
        for label,species in (("b","baryon"),("c","fdm")):
            field = row["direct_fields"][species]
            if not {"newtonian","volume_shift"} <= field.keys() or not np.isfinite(list(field.values())).all():
                raise ValueError("Incomplete coordinate density export")
            scale = max(scale, *(abs(field[k]) for k in ("count","synchronous","newtonian","volume_shift")))
            if abs(field["newtonian"]+field["volume_shift"]-field["count"]) > 1.e-13*scale:
                raise ValueError("Inconsistent volume conversion")
            shifts.append(field["count"]-field["synchronous"])
            modes["delta"+label].append(field[density])
            modes["vel"+label].append(-H/(1+z)/row["k_Mpc_inv"]*field["velocity"])
        if abs(shifts[0]-shifts[1]) > 1.e-13*scale:
            raise ValueError("Gauge shift differs between species")
        source = -1.5*(100/299792.458)**2*(1+z)*(wb*modes["deltab"][-1]+wf*modes["deltac"][-1])
        unit = np.asarray(row["vector"])/np.linalg.norm(row["vector"])
        predicted = source*np.array(row["response_xyz"])
        forecast.append(dict(vector=row["vector"], source=source, common_count_shift=shifts[0],
                             mesh_xyz=predicted.tolist(), longitudinal_minus_psi=float(unit@predicted-row["k2_psi"])))
    return {key:np.asarray(value) for key,value in modes.items()},forecast


def prepare(run, source, *, oblique=False, continuity=None, gravity=None, direct_density=None):
    with np.load(source, allow_pickle=False) as archive:
        data = {key: archive[key] for key in archive.files}
    if data.pop("schema").item() != "rar_signed_v1":
        raise ValueError("Expected dimensionless signed modes")
    k = data.pop("k_Mpc_inv")
    if k.ndim != 1 or k.size < 2 or not np.isfinite(k).all() or k[0] <= 0 or np.any(np.diff(k) <= 0):
        raise ValueError("Invalid wave numbers")
    z, H, h0, wb, wf, mass = (float(data.pop(key).item()) for key in
                              ("z", "H_km_s_Mpc", "H0", "ombh2", "fdmh2", "mass_eV"))
    if z not in (19, 49, 99) or not np.isfinite(H) or H <= 0 or (h0, wb, wf, mass) != (67, .022, .12, 1e-22):
        raise ValueError("Unexpected reader cosmology")
    a, h = 1 / (1 + z), h0 / 100
    om, ob = (wb + wf) / h**2, wb / h**2
    length = 25 / h
    vectors = [(1,0,0), (0,0,8)]
    offsets = [.3,-.7]
    if oblique:
        vectors.append((2,-3,6))
        offsets.append(.45)
    lengths = np.linalg.norm(vectors, axis=1)
    target = 2 * np.pi * lengths / length
    if target[0] < k[0] or target.max() > k[-1] or target[0] < 10 * a * H / 299792.458:
        raise ValueError("Require resolved, subhorizon modes within transfer range")

    def sample(name):
        values = data[name]
        if values.shape != k.shape or not np.isfinite(values).all():
            raise ValueError(name)
        return np.interp(np.log(target), np.log(k), values)

    modes = {}
    for label, species in (("b", "baryon"), ("c", "fdm")):
        modes["delta" + label] = sample("delta_" + species)
        # Re[i exp(i theta)] = -sin(theta), V = -div(v)/(aH).
        modes["vel" + label] = -a * H / target * sample("v_newtonian_" + species)
    checked = None
    if continuity is not None:
        checked = check_modes(json.loads(continuity.read_text()),z,vectors,target,
                              sample("v_newtonian_baryon"),sample("v_newtonian_fdm"))
    budget = None
    if gravity is not None:
        budget = gravity_budget(gravity, z, vectors, target, modes, wb, wf, H)
    direct_forecast = None
    if direct_density is not None:
        modes,direct_forecast = direct_pair(budget,direct_density,wb,wf,z,H)
    peak = max(np.abs(modes[key]).max() for key in ("velb", "velc"))
    if not np.isfinite(peak) or peak == 0:
        raise ValueError("No velocity signal")
    scale = .001 / peak
    zz, yy, xx = np.indices((SIZE,) * 3)
    angle = np.array([2*np.pi*(i*xx+j*yy+l*zz)/SIZE + offset
                      for (i,j,l), offset in zip(vectors,offsets,strict=True)])
    directions = np.asarray(vectors)/lengths[:,None]
    fields = {"posc" + axis: np.zeros_like(xx) for axis in "xyz"}
    for label in ("b", "c"):
        d, v = scale * modes["delta" + label], scale * modes["vel" + label]
        if not np.isfinite([d, v]).all() or np.abs(d).sum() >= .1:
            raise ValueError("Invalid linear amplitudes")
        fields["delta" + label] = np.einsum("i,ijkl->jkl",d,np.cos(angle))
        velocity = np.einsum("i,ia,ijkl->ajkl",v,directions,np.sin(angle))
        for axis,component in zip("xyz",velocity,strict=True):
            fields["vel" + label + axis] = component
    fields["delta"] = (wb*fields["deltab"] + wf*fields["deltac"]) / (wb + wf)
    header = HEADER.pack(SIZE, SIZE, SIZE, length/SIZE, 0., 0., 0., a, om, 1-om, h0, ob)
    ic = run / "ic"
    ic.mkdir()
    for name, values in fields.items():
        with (ic / ("ic_" + name)).open("xb") as stream:
            stream.write(record(header))
            for plane in values.astype("<f4"):
                stream.write(record(plane.tobytes()))
    report = dict(vectors=vectors, offsets_rad=offsets, z=z, H_km_s_Mpc=H, k_Mpc_inv=target.tolist(), curvature_amplitude=scale,
                  amplitudes={key: (scale*value).tolist() for key, value in modes.items()})
    report["reader_continuity"] = checked
    if direct_density is None:
        report["gravity_forecast"] = budget
    else:
        report["density_convention"] = "direct_"+direct_density
        report["velocity_convention"] = "direct_newtonian"
        report["direct_gravity_forecast"] = direct_forecast
        report["interpolated_reference"] = budget
        report["interpolated_continuity"] = report.pop("reader_continuity")
    with (run / "signed_modes.json").open("x") as stream:
        json.dump(report, stream, indent=2, allow_nan=False)


def configure(run, template, z):
    """Request the unevolved state before any integration step."""
    with (run/"ic/ic_deltac").open("rb") as stream:
        header = read_header(stream)
    a, om, ol, h0, ob = header[7:]
    if z not in (19,49,99) or a != float(np.float32(1/(1+z))) or h0 != 67.:
        raise ValueError("Wrong transfer epoch or H0")
    # The GRAFIC epoch is rounded independently of the initial FRW state.
    # An already-passed threshold requests step-zero output without adjusting dt.
    initial_output = 0.99 * a
    lines = template.read_text().splitlines()
    for key,value in dict(omega_b=ob,omega_m=om,omega_l=ol,h0=h0,aout=initial_output).items():
        index, = [i for i,line in enumerate(lines) if line.startswith(" "+key+"=")]
        lines[index] = f" {key}={value}"
    with (run/"signed.nml").open("x") as stream:
        stream.write("\n".join(lines)+"\n")
    return initial_output


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    parser.add_argument("source", type=Path)
    parser.add_argument("--redshift",type=int,choices=(19,49,99))
    parser.add_argument("--oblique",action="store_true")
    parser.add_argument("--continuity", type=Path)
    parser.add_argument("--direct-density",choices=("synchronous","count"))
    args = parser.parse_args()
    if args.direct_density and args.redshift is None:
        parser.error("Direct staging requires --redshift")
    parser_error = args.redshift is not None and args.continuity is None
    if parser_error:
        parser.error("Native signed staging requires --continuity")
    prepare(args.run, args.source, oblique=args.oblique, continuity=args.continuity,
            gravity=args.continuity.parent if args.redshift is not None else None, direct_density=args.direct_density)
    if args.redshift is not None:
        print(configure(args.run, Path(__file__).with_name("fdm_grafic_phase.nml"),args.redshift))
