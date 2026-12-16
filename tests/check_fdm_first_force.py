"""Compare the first cosmological gravity solve with the two initial density fields."""
import argparse
import json
from pathlib import Path

import h5py
import numpy as np

from check_fdm_grafic_phase import read_uniform_gravity_fields
from analyze_qumond_spherical_reference import periodic_poisson, fourth_order_force


def direct_predictions(info):
    """Rebuild each source from the selected signed amplitudes and check both density choices."""
    kind = info["density_convention"]
    if (kind not in ("direct_count", "direct_synchronous") or "gravity_forecast" in info
            or info["velocity_convention"] != "direct_newtonian"):
        raise ValueError("Ambiguous direct transfer convention")
    selected = kind.removeprefix("direct_")
    scale = info["curvature_amplitude"]
    factor = -1.5*(100/299792.458)**2*(1+info["z"])
    rows = []
    for i,(direct,ref) in enumerate(zip(info["direct_gravity_forecast"],info["interpolated_reference"],strict=True)):
        if direct["vector"] != ref["vector"]:
            raise ValueError("Inconsistent direct transfer order")
        fields = ref["direct_fields"]
        source = {}
        for name in ("synchronous","count"):
            source[name] = factor*(.022*fields["baryon"][name]+.12*fields["fdm"][name])
        for key,species in (("b","baryon"),("c","fdm")):
            np.testing.assert_allclose(info["amplitudes"]["delta"+key][i],scale*fields[species][selected],
                                       rtol=1.e-12,atol=0.,equal_nan=False)
        response = np.asarray(ref["response_xyz"])
        expected = source[selected]*response
        np.testing.assert_allclose(direct["mesh_xyz"],expected,rtol=1.e-12,atol=0.,equal_nan=False)
        np.testing.assert_allclose(direct["source"],source[selected],rtol=1.e-12,atol=0.,equal_nan=False)
        shift = factor*.142*direct["common_count_shift"]
        np.testing.assert_allclose(source["count"]-source["synchronous"],shift,rtol=1.e-11,
                                   atol=1.e-13*max(map(abs,source.values())),equal_nan=False)
        rows.append(dict(vector=direct["vector"],k2_psi=ref["k2_psi"],prediction=expected,
                         count_minus_sync=shift*response))
    return rows


def signed_projection(force, info, a, *, components=None):
    """Return signed sine and cosine coefficients in k² potential units per curvature."""
    scale = info["curvature_amplitude"]
    if force.shape != (3, 32, 32, 32) or not np.isfinite(scale) or scale <= 0:
        raise ValueError("Invalid signed mesh or normalization")
    np.testing.assert_allclose(a, 1/(1+info["z"]), rtol=6e-8, atol=0)
    spectrum = np.fft.fftn(force, axes=(1, 2, 3)) * (2/32**3)
    if components is not None:
        if components.shape!=(2,*force.shape) or not np.isfinite(components).all():
            raise ValueError("Invalid gas and wave force meshes")
        parts = np.fft.fftn(components, axes=(2,3,4)) * (2/32**3)
    rows = []
    if info["vectors"] != [[1,0,0], [0,0,8], [2,-3,6]]:
        raise ValueError("Unexpected signed wavevectors")
    direct = "density_convention" in info
    forecasts = direct_predictions(info) if direct else info["gravity_forecast"]
    for mode, offset, forecast in zip(info["vectors"], info["offsets_rad"], forecasts, strict=True):
        if forecast["vector"] != mode:
            raise ValueError("Wrong forecast order")
        length = np.linalg.norm(mode)
        unit = np.asarray(mode)/length
        # Unit-box force is -grad(phi_code), phi_code = a² phi / (L H0/c)².
        conversion = (2*np.pi*length)*(67/299792.458)**2/(a*a*scale)
        measured = 1j * np.exp(-1j*offset) * spectrum[(slice(None), *mode)] * conversion
        prediction = (forecast["prediction"] if direct else
                      forecast["interpolated_sync"] * np.asarray(forecast["response_xyz"]))
        norm = np.linalg.norm(prediction)
        if not np.isfinite(norm) or norm <= 0:
            raise ValueError("Unresolved signed gravity forecast")
        error = np.linalg.norm(measured - prediction)/norm
        if not np.isfinite(error) or error > 3.e-5:
            raise ValueError(f"Signed gravity mismatch at {mode}: {error}")
        longitudinal = unit @ measured.real
        rows.append(dict(vector=mode, relative_error=float(error), sine_xyz=measured.real.tolist(),
                         cosine_xyz=measured.imag.tolist(), transverse_xyz=(measured.real-longitudinal*unit).tolist(),
                         measured_minus_psi=float(longitudinal-forecast["k2_psi"]),
                         measured_minus_forecast=float(longitudinal-unit@prediction)))
        if components is not None:
            # Compare each independent pre-drift density solve with the signed
            # transfer prediction before subtracting their sum from saved gravity.
            i = len(rows)-1
            amplitudes = np.array([info["amplitudes"][key][i] for key in ("deltab","deltac")])
            factor = -1.5*(100/299792.458)**2*(1+info["z"])/scale
            source = factor*np.array([.022,.12])*amplitudes
            response = (info["interpolated_reference"][i] if direct else forecast)["response_xyz"]
            expected = source[:,None]*np.asarray(response)
            np.testing.assert_allclose(expected.sum(axis=0),prediction,rtol=1.e-11,atol=norm*1.e-13)
            reconstructed = 1j*np.exp(-1j*offset)*parts[(slice(None),slice(None),*mode)]*conversion
            diff = reconstructed-expected
            sizes = np.linalg.norm(expected,axis=1)
            if np.any(sizes<=0) or not np.isfinite(sizes).all():
                raise ValueError("Unresolved component source")
            relative = np.linalg.norm(diff,axis=1)/sizes
            if not np.isfinite(relative).all() or max(relative)>3.e-5:
                raise ValueError(f"Gas or wave force mismatch at {mode}: {relative}")
            solver = measured-reconstructed.sum(axis=0)
            terms = np.vstack((diff,solver))
            gram = (terms@terms.conj().T).real/norm**2
            np.testing.assert_allclose(terms.sum(axis=0),measured-prediction,rtol=1.e-10,
                                       atol=1.e-13*sizes.sum())
            rows[-1]["source_budget"] = dict(
                order=["gas","wave","solver"],source_norm_over_total=(sizes/norm).tolist(),
                relative_to_own_source=relative.tolist(),sine_errors_xyz=terms.real.tolist(),
                cosine_errors_xyz=terms.imag.tolist(),gram_over_total_power=gram.tolist(),
                solver_relative_to_total=float(np.linalg.norm(solver)/norm))
        if direct:
            rows[-1].update(density_convention=info["density_convention"], predicted_xyz=prediction.tolist(),
                            count_minus_sync_xyz=forecast["count_minus_sync"].tolist())
    return rows


def paired_shift(sync, count):
    """Compare the complex count-minus-synchronous response with the sum of both error budgets."""
    result = []
    for left,right in zip(sync,count,strict=True):
        if (left["density_convention"]!="direct_synchronous" or right["density_convention"]!="direct_count"
                or left["vector"]!=right["vector"]):
            raise ValueError("Wrong density pairing")
        expected = np.asarray(left["count_minus_sync_xyz"])
        np.testing.assert_array_equal(expected,right["count_minus_sync_xyz"])
        predicted = [np.asarray(row["predicted_xyz"]) for row in (left,right)]
        budget = 3.e-5*sum(np.linalg.norm(x) for x in predicted)
        np.testing.assert_allclose(predicted[1]-predicted[0],expected,rtol=1.e-11,atol=budget*1.e-8)
        sine,cosine = [np.asarray(right[key])-left[key] for key in ("sine_xyz","cosine_xyz")]
        error = np.linalg.norm(sine+1j*cosine-expected)
        signal = np.linalg.norm(expected)
        if not np.isfinite([budget,error,signal]).all() or error>budget:
            raise ValueError("Inconsistent paired force residual")
        result.append(dict(vector=left["vector"],sine_shift=sine.tolist(),cosine_shift=cosine.tolist(),
                           expected_shift=expected.tolist(),absolute_error=float(error),budget=float(budget),
                           status="resolved" if signal>budget else "unresolved"))
        if "source_budget" in left or "source_budget" in right:
            terms = []
            for row in (left,right):
                part = row.get("source_budget",{})
                if part.get("order")!=["gas","wave","solver"]:
                    raise ValueError("Missing or reordered component error budget")
                values = np.asarray(part["sine_errors_xyz"])+1j*np.asarray(part["cosine_errors_xyz"])
                if values.shape!=(3,3) or not np.isfinite(values).all():
                    raise ValueError("Invalid source budget")
                terms.append(values)
            changes = terms[1]-terms[0]
            np.testing.assert_allclose(changes.sum(axis=0),sine+1j*cosine-expected,
                                       atol=budget*1.e-8,rtol=1.e-10,equal_nan=False)
            result[-1]["shift_error_budget"] = dict(order=["gas","wave","solver"],
                sine_xyz=changes.real.tolist(),cosine_xyz=changes.imag.tolist(),
                gram_over_budget_squared=((changes@changes.conj().T).real/budget**2).tolist())
    if len(result)!=3:
        raise ValueError("Incomplete mode pair")
    return result


def compare_runs(sync, count, current):
    for name in ("analysis_revision.txt","transfer.sha256","executable.sha256","effective.nml",
                 *(f"ic/ic_vel{s}{d}" for s in "bc" for d in "xyz")):
        if (sync/name).read_bytes()!=(count/name).read_bytes():
            raise ValueError("Mismatched paired input "+name)
    a,b = [json.loads((path/"signed_modes.json").read_text()) for path in (sync,count)]
    for key in ("z","H_km_s_Mpc","curvature_amplitude","vectors","offsets_rad","interpolated_reference"):
        if a[key]!=b[key]:
            raise ValueError("Mismatched direct transfer inputs")
    prior = json.loads((sync/"force.json").read_text())
    if current["initial_a"]!=prior["initial_a"]:
        raise ValueError("Mismatched initial epoch")
    return paired_shift(prior["signed_modes"],current["signed_modes"])


def check_force(run, start=0, *, signed=False, fit_components=True, wave_response=None):
    first, second = [run / f"output_{i:05d}/data_{i:05d}.h5" for i in (start+1, start+2)]
    epochs = []
    for step, path in enumerate((first, second), start):
        with h5py.File(path, "r") as handle:
            attrs = handle["header"].attrs
            if np.asarray(attrs["nstep_coarse"]).item() != step:
                raise ValueError("Expected consecutive coarse steps")
            epochs.append(tuple(float(np.asarray(attrs[k]).item())
                                for k in ("aexp", "time", "omega_m", "omega_b")))
    (a, t, om, ob), (a1, t1, om1, ob1) = epochs
    if not (np.isfinite(epochs).all() and 0 < a < a1 and t < t1
            and 0 < ob < om and (om, ob) == (om1, ob1)):
        raise ValueError("Inconsistent cosmological sequence")
    wave, _, box, n = read_uniform_gravity_fields(first, ("psi_re", "psi_im"))
    gas, _, _, _ = read_uniform_gravity_fields(first, ("uold_1",), group="hydro")
    saved, _, box1, n1 = read_uniform_gravity_fields(second, ("phi", "f_1", "f_2", "f_3"))
    if box != 1 or box1 != box or n1 != n:
        raise ValueError("Expected identical periodic unit meshes")
    dx = box / n
    densities = (gas[0], np.sum(wave**2, axis=0))
    # The stored force was computed before the wave and gas advanced.
    potentials = [periodic_poisson(rho, dx) * (1.5 * om * a / (4 * np.pi))
                  for rho in densities]
    forces = np.stack([fourth_order_force(phi, dx) for phi in potentials])
    design = forces.reshape(2, -1).T
    report = dict(initial_a=a, next_a=a1)
    if signed:
        if start != 0:
            raise ValueError("Signed forecast applies only to the first force")
        # Physical transfer modes can be nearly proportional. Check their sum without fitting two weights.
        report["signed_modes"] = signed_projection(saved[1:], json.loads((run/"signed_modes.json").read_text()), a,
                                                   components=forces)
    elif fit_components:
        if np.linalg.cond(design) > 10:
            raise ValueError("The two forces cannot be separated reliably")
        weights = np.linalg.lstsq(design, saved[1:].ravel(), rcond=None)[0]
        report.update(gas_force_coefficient=float(weights[0]), wave_force_coefficient=float(weights[1]))
    for name, measured, expected in (
        ("potential", saved[0] - saved[0].mean(), sum(potentials)),
        ("force", saved[1:], forces.sum(axis=0)),
    ):
        report[name + "_relative_l2"] = float(np.linalg.norm(measured - expected)
                                              / np.linalg.norm(expected))
    if (not np.isfinite([report["force_relative_l2"], report["potential_relative_l2"]]).all()
            or (not signed and fit_components and (not np.isfinite(weights).all() or max(abs(weights - 1)) > 1e-7))
            or max(report["force_relative_l2"], report["potential_relative_l2"]) > 1e-7):
        raise ValueError(f"Stored gravity solve disagrees with pre-drift mass: {report}")
    if start:
        # Replace only one source with its preceding density. Keep the
        # current scale factor and the other source fixed in each test.
        prior = run / f"output_{start:05d}/data_{start:05d}.h5"
        prev_wave, _, prev_box, prev_n = read_uniform_gravity_fields(prior, ("psi_re", "psi_im"))
        prev_gas, _, _, _ = read_uniform_gravity_fields(prior, ("uold_1",), group="hydro")
        if prev_box != box or prev_n != n:
            raise ValueError("Previous source mesh differs")
        norm = np.linalg.norm(forces.sum(axis=0))
        if wave_response is not None:
            report["wave_response"] = wave_response(
                prev_wave[0]+1j*prev_wave[1],prev_gas[0],densities[1],1.5*om*a,norm)
        for i, stale in enumerate((prev_gas[0],np.sum(prev_wave**2,axis=0))):
            name = ("gas","wave")[i]
            delta = periodic_poisson(stale-densities[i],dx) * (1.5 * om * a / (4*np.pi))
            change = fourth_order_force(delta,dx)
            gap = float(np.linalg.norm(change)/norm)
            stale_error = float(np.linalg.norm(saved[1:]-forces.sum(axis=0)-change)/norm)
            if not np.isfinite([gap,stale_error]).all():
                raise ValueError("Nonfinite previous source comparison")
            report[name+"_update"] = dict(force_shift_relative_l2=gap,
                                          stale_error_relative_l2=stale_error,
                                          resolved=gap>2.e-7 and stale_error>1.e-7)
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    parser.add_argument("--signed", action="store_true")
    parser.add_argument("--sync-run",type=Path)
    args = parser.parse_args()
    result = check_force(args.run, signed=args.signed)
    if args.sync_run:
        result["paired_shift"] = compare_runs(args.sync_run,args.run,result)
    print(json.dumps(result, indent=2, allow_nan=False))
