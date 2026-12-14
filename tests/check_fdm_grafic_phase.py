"""Audit a saved initial FDM wave against signed velocity and density GRAFIC fields."""

import argparse
import json
from pathlib import Path
import sys

import h5py
import numpy as np

from check_grafic_zoom_reader import INT, read_header

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "provenance/tools"))
from analyze_qumond_spherical_reference import periodic_poisson, read_uniform_gravity_fields
from fdm_phase_velocity_response import response


def read_grafic(path):
    with path.open("rb") as stream:
        header = read_header(stream)
        nx, ny, nz = header[:3]
        plane_bytes = 4 * nx * ny
        planes = []
        for _ in range(nz):
            leading = stream.read(4)
            values = stream.read(plane_bytes)
            trailing = stream.read(4)
            if leading != INT.pack(plane_bytes) or len(values) != plane_bytes or trailing != leading:
                raise ValueError(f"Malformed GRAFIC plane in {path}")
            planes.append(np.frombuffer(values, dtype="<f4").reshape(ny, nx))
        if stream.read(1):
            raise ValueError(f"Unexpected extra GRAFIC records in {path}")
    cube = np.asarray(planes, dtype=float).transpose(2, 1, 0)
    if not np.isfinite(cube).all():
        raise ValueError(f"Nonfinite GRAFIC input in {path}")
    return header, cube


def phase_reference(velocity, dx, hbar_code):
    """Apply the periodic centred-divergence and seven-point Laplacian symbols."""
    q = np.array(np.meshgrid(*(2 * np.pi * np.fft.fftfreq(n) for n in velocity.shape[1:]), indexing="ij"))
    sine = np.where(abs(q) == np.pi, 0., np.sin(q))
    laplacian = -4 * np.sum(np.sin(q / 2)**2, axis=0)
    divergence = 1j * dx * np.sum(sine * np.fft.fftn(velocity, axes=(1, 2, 3)), axis=0)
    potential = np.divide(divergence, laplacian, out=np.zeros_like(divergence), where=laplacian != 0.)
    return np.fft.ifftn(potential).real / hbar_code


def phase_metrics(wave, density, phase):
    np.testing.assert_allclose(abs(wave)**2, density, rtol=1e-10, atol=0.)
    if np.linalg.norm(phase) == 0.:
        raise ValueError("The signed phase test requires nonzero reconstructed phase")
    unit_wave = wave / abs(wave)
    reference = np.exp(1j * phase)
    # The scalar velocity does not determine the global phase of the wave.
    alignment = np.angle(np.vdot(reference, unit_wave))
    difference = np.angle(unit_wave * np.conj(reference) * np.exp(-1j * alignment))
    phase_error = np.linalg.norm(difference) / np.linalg.norm(phase)
    if not np.isfinite(phase_error) or phase_error > 1e-8:
        raise ValueError(f"Wrong signed FDM phase: relative L2={phase_error}")
    return {
        "relative_phase_l2": float(phase_error),
        "maximum_phase_error_rad": float(np.max(abs(difference))),
        "maximum_wave_density_relative_error": float(np.max(abs(abs(wave)**2 / density - 1))),
        "largest_principal_neighbor_phase_rad": float(max(
            np.max(abs(np.angle(np.roll(unit_wave, 1, axis=axis) * np.conj(unit_wave)))) for axis in range(3)
        )),
    }



def wave_velocity(wave, phase, dx, hbar_code):
    """Recover the periodic centred velocity from the signed neighbour phase jumps."""
    if any(np.max(abs(np.roll(phase, -1, axis=axis) - phase)) >= np.pi for axis in range(3)):
        raise ValueError("Reference phase jumps exceed the unambiguous range")
    velocity = np.empty((3, *wave.shape))
    for axis in range(3):
        jump = np.angle(np.roll(wave, -1, axis=axis) * np.conj(wave))
        velocity[axis] = hbar_code * (jump + np.roll(jump, 1, axis=axis)) / (2 * dx)
    return velocity


def mode_readback(wave, velocity, phase, dx, hbar_code, modes):
    """Compare selected signed modes of the observed and expected velocity response."""
    measured = wave_velocity(wave, phase, dx, hbar_code)
    initial_fft = np.fft.fftn(velocity, axes=(1, 2, 3))
    measured_fft = np.fft.fftn(measured, axes=(1, 2, 3))
    results = []
    for mode in modes:
        q = 2 * np.pi * np.asarray(mode) / np.asarray(wave.shape)
        if not np.any(q) or np.any(abs(q) >= np.pi):
            raise ValueError("Choose a nonzero mode in the interior of the Nyquist band")
        index = (slice(None), *mode)
        original = initial_fft[index]
        recovered = measured_fft[index]
        scale = np.vdot(original, original).real
        if scale <= np.finfo(float).tiny:
            raise ValueError(f"Mode {mode} is absent from the input velocities")
        expected = response(q) @ original
        np.testing.assert_allclose(np.linalg.norm(recovered - expected) / np.sqrt(scale), 0., atol=1e-8)
        fraction = np.vdot(original, recovered) / scale
        results.append(dict(mode=list(mode), signed_velocity_fraction=float(fraction.real),
                            quadrature_fraction=float(fraction.imag),
                            expected_signed_velocity_fraction=float(np.vdot(original, expected).real/scale)))
    return results


def velocity_bands(wave, velocity, phase, dx, hbar_code):
    """Separate numerical loss of input power from disagreement with the phase stencil."""
    measured = wave_velocity(wave, phase, dx, hbar_code)
    frequencies = np.meshgrid(*(2 * np.fft.fftfreq(n) for n in wave.shape), indexing="ij", sparse=True)
    radius = np.sqrt(sum(q**2 for q in frequencies))
    edges = np.array([0., .25, .5, .75, 1., np.inf])
    band = (np.searchsorted(edges, radius, side="right") - 1).ravel()
    counts = np.bincount(band, minlength=len(edges) - 1)
    counts[0] -= 1  # The periodic phase has no homogeneous velocity degree of freedom.
    powers = np.zeros((5, len(edges) - 1))
    for axis in range(3):
        expected = (hbar_code / (2 * dx)) * (
            np.roll(phase, -1, axis=axis) - np.roll(phase, 1, axis=axis)
        )
        original_fft, measured_fft, expected_fft = (
            np.fft.fftn(field, norm="forward") for field in (velocity[axis], measured[axis], expected)
        )
        spectra = (abs(original_fft)**2, abs(measured_fft)**2, abs(expected_fft)**2,
                   abs(measured_fft - expected_fft)**2, (original_fft.conj() * measured_fft).real)
        for total, spectrum in zip(powers, spectra, strict=True):
            spectrum[0, 0, 0] = 0.
            total += np.bincount(band, weights=spectrum.ravel(), minlength=len(total))

    total_input_power = powers[0].sum()
    residual = np.sqrt(powers[3].sum() / total_input_power) if total_input_power > 0 else np.inf
    if not np.isfinite(residual) or residual > 1e-8:
        raise ValueError("Recovered FDM velocity differs from the discrete phase gradient")
    power_floor = 1e-12 * total_input_power

    records = []
    for lo, hi, count, (original, measured, expected, error, cross) in zip(
        edges[:-1], edges[1:], counts, powers.T, strict=True
    ):
        resolved_input = original > power_floor
        records.append({
            "k_per_axis_nyquist_min_inclusive": lo,
            "k_per_axis_nyquist_max_exclusive": hi if np.isfinite(hi) else None,
            "fourier_mode_count": int(count),
            "input_velocity_power_code": original,
            "recovered_velocity_power_code": measured,
            "expected_discrete_velocity_power_code": expected,
            "recovered_to_input_power": measured / original if resolved_input else None,
            "in_phase_amplitude_over_input": cross / original if resolved_input else None,
            "residual_l2_over_input_l2": np.sqrt(error / original) if resolved_input else None,
        })
    return records


def density_rates(wave, dx, hbar_code):
    """Instantaneous contrast rates for the seven-point kinetic operator and its linearization."""
    if (wave.ndim != 3 or not np.isfinite(wave).all() or np.any(abs(wave) == 0)
            or not 0 < dx < np.inf or not 0 < hbar_code < np.inf):
        raise ValueError("Need a finite nodeless wave and positive scales")
    mean = np.mean(abs(wave)**2)
    exact = np.zeros(wave.shape)
    linear = np.zeros_like(exact)
    for axis in range(3):
        link = np.conj(wave)*np.roll(wave,-1,axis=axis)
        # Linearize about uniform density and zero phase difference.
        for rate,flux in ((exact,link.imag/mean),(linear,np.angle(link))):
            rate -= (flux-np.roll(flux,1,axis=axis))*(hbar_code/dx**2)
    for rate in (exact,linear):
        if not np.isfinite(rate).all() or abs(rate.sum()) > 1.e-12*np.abs(rate).sum():
            raise ValueError("Nonconservative wave density rate")
    return exact,linear


def density_curvature(wave, phi, dx, hbar_code):
    """Differentiate the exact link current, splitting kinetic and gravitational terms."""
    if (wave.ndim!=3 or phi.shape!=wave.shape or not np.isrealobj(phi)
            or not np.isfinite(wave).all() or not np.isfinite(phi).all()
            or not 0<dx<np.inf or not 0<hbar_code<np.inf):
        raise ValueError("Invalid wave or potential")
    mean = np.mean(abs(wave)**2)
    if not 0<mean<np.inf:
        raise ValueError("Invalid mean wave density")
    lap = sum(np.roll(wave,1,i)+np.roll(wave,-1,i)-2*wave for i in range(3))/dx**2
    drift = .5j*hbar_code*lap
    kinetic, gravity = np.zeros((2,*wave.shape))
    for i in range(3):
        right = np.roll(wave,-1,i)
        product = np.conj(drift)*right+np.conj(wave)*np.roll(drift,-1,i)
        kick = (phi-np.roll(phi,-1,i))*(np.conj(wave)*right).real
        for term,flux in ((kinetic,hbar_code*product.imag),(gravity,kick)):
            term -= (flux-np.roll(flux,1,i))/(dx**2*mean)
    for term in (kinetic,gravity):
        if not np.isfinite(term).all() or abs(term.sum())>1.e-12*np.abs(term).sum():
            raise ValueError("Nonconservative wave curvature")
    return kinetic,gravity


def linear_curvature(q, dx, hbar_code, source, fb, gas_over_wave):
    """Contrast acceleration per unit wave contrast in supercomoving code time."""
    k2 = (q@q)/dx**2
    grid_k2 = 4*np.sum(np.sin(q/2)**2)/dx**2
    gravity = source*((1-fb)+fb*gas_over_wave)
    pressure = (.5*hbar_code*k2)**2
    fraction = (grid_k2/k2)**2
    continuum = gravity-pressure
    grid = gravity-pressure*fraction
    return dict(gravity=gravity,continuum_kinetic=-pressure,grid_kinetic=-pressure*fraction,
                kinetic_fraction=fraction,continuum_total=continuum,grid_total=grid,
                opposite_signs=bool((continuum<0<grid) or (grid<0<continuum)))


def relative_motion(q, vectors, factor, vb, vc, linear, exact):
    """Compare measured gas and wave coefficients with identical spatial operators.

    Density rates are normalized by the signed continuum wave rate. The gas
    rate is a linear centred divergence, not the live hydro flux.
    """
    q = np.asarray(q,float)
    matrix = response(q)
    if (q.shape!=(3,) or not 0<np.linalg.norm(q) or np.any(abs(q)>=np.pi)
            or np.shape(vectors)!=(2,3) or not np.isfinite(vectors).all()
            or not np.isfinite([factor,vb,vc,linear,exact]).all() or vc==0
            or not np.isclose(abs(factor),1.,rtol=0.,atol=1.e-12)):
        raise ValueError("Expected a resolved signed velocity pair")
    n = q/np.linalg.norm(q)
    gas,wave = np.asarray(vectors,complex)/(-1j*factor)
    raw = gas-wave
    filtered = matrix@gas
    matched = filtered-wave
    mismatch = gas-filtered
    expected = (vb-vc)*(matrix@n)
    # Scale by the input amplitudes. The physical difference can vanish.
    scale = max(abs(vb),abs(vc))
    rate_g = np.sin(q)@gas/(np.linalg.norm(q)*vc)
    rate_expected = (vb/vc-1.)*(q@np.sin(q))/(q@q)
    if (np.linalg.norm(matched-expected)>2.e-5*scale or
            abs(rate_g-linear-rate_expected)>2.e-5*scale/abs(vc)):
        raise AssertionError("Inconsistent gas and wave relative response")

    def components(v):
        along = n@v
        return dict(parallel_kms=float(along.real),quadrature_kms=float(along.imag),
                    transverse_norm_kms=float(np.linalg.norm(v-along*n)),
                    vector_power_km2_s2=float(np.vdot(v,v).real))
    return dict(input_parallel_kms=float(vb-vc),raw=components(raw),
                matched=components(matched),operator_mismatch=components(mismatch),
                power_cross_km2_s2=float(2*np.vdot(matched,mismatch).real),
                matched_linear_rate_fraction=float((rate_g-linear).real),
                matched_linear_rate_quadrature=float((rate_g-linear).imag),
                expected_linear_rate_fraction=float(rate_expected),
                wave_nonlinear_rate_fraction=float((exact-linear).real),
                wave_nonlinear_rate_quadrature=float((exact-linear).imag))


def coherent_readback(run, header, gas, momentum, wave, phase, velocity_unit, hbar_code, signed=False):
    """Check gas momentum and signed cross-component amplitudes on the prescribed modes."""
    expected = []
    for axis in "xyz":
        hdr,component = read_grafic(run/"ic"/f"ic_velb{axis}")
        if hdr != header:
            raise ValueError("Mismatched gas velocity header")
        expected.append(component)
    gas_v = momentum/gas*velocity_unit/1e5
    np.testing.assert_allclose(gas_v,expected,rtol=1.e-6,atol=1.e-12)
    wave_v = wave_velocity(wave,phase,1./header[0],hbar_code)*velocity_unit/1e5
    exact_rate,linear_rate = density_rates(wave,1./header[0],hbar_code)
    fb = header[11]/header[8]
    source = 1.5*header[8]*header[7]
    phi = periodic_poisson(gas+abs(wave)**2,1./header[0])*(source/(4*np.pi))
    kinetic,gravity = density_curvature(wave,phi,1./header[0],hbar_code)
    def amplitude(field, mode):
        return 2*np.fft.fftn(field)[mode]/field.size
    results = []
    targets = (
            ((1,0,0),0,.3,.05,.04,-.001,-.0006),
            ((0,0,8),2,-.7,-.025,-.01,.002,.0005))
    if signed:
        report = json.loads((run/"signed_modes.json").read_text())
        z = report["z"]
        if z not in (19,49,99) or header[:3] != (32,32,32):
            raise ValueError("Invalid signed epoch or mesh")
        np.testing.assert_allclose([header[i] for i in (3,7,8,9,10,11)],
            [25/.67/32,1/(1+z),.142/.67**2,1-.142/.67**2,67.,.022/.67**2],rtol=6e-8,atol=0.)
        if len(report.get("vectors",[])) == 3:
            targets = (*targets, ((2,-3,6),None,.45,0.,0.,0.,0.))
        vectors = [row[0] for row in targets]
        if "vectors" in report:
            np.testing.assert_array_equal(report["vectors"],vectors)
            np.testing.assert_array_equal(report["offsets_rad"],[row[2] for row in targets])
        np.testing.assert_allclose(report["k_Mpc_inv"],2*np.pi*.67/25*np.linalg.norm(vectors,axis=1),
                                   rtol=1e-12,atol=0.)
        values = np.array([report["amplitudes"][key] for key in ("deltac","deltab","velc","velb")])
        if values.shape != (4,len(targets)) or not np.all(np.isfinite(values) & (values!=0)):
            raise ValueError("Need nonzero signed modes per field")
        targets = [(*row[:3],*values[:,i]) for i,row in enumerate(targets)]
    for mode,_,offset,dc,db,vc,vb in targets:
        direction = np.array(mode)/np.linalg.norm(mode)
        stencil = response(2*np.pi*np.array(mode)/header[0]) @ direction
        transfer = direction @ stencil
        factor = np.exp(1j*offset)
        densities = np.array([amplitude(gas/fb-1,mode),amplitude(abs(wave)**2/(1-fb)-1,mode)])
        density_error = densities/(factor*np.array([db,dc]))-1
        vectors = np.array([[amplitude(component,mode) for component in field] for field in (gas_v,wave_v)])
        normalized = vectors/(-1j*factor*np.array([vb,vc])[:,None])
        vector_error = np.linalg.norm(normalized-[direction,stencil],axis=1)/[1.,np.linalg.norm(stencil)]
        maximum = max(abs(density_error).max(),vector_error.max())
        if not np.isfinite(maximum) or maximum > 1.e-5:
            raise AssertionError(f"Incorrect density or velocity vector at {mode}: {maximum}")
        projected = vectors @ direction
        transverse = normalized[1] - (normalized[1] @ direction)*direction
        # The phase Poisson inverse cancels the kinetic Laplacian at linear order.
        q = 2*np.pi*np.asarray(mode)/header[0]
        prediction = float(q @ np.sin(q)/(q @ q))
        continuum = -factor*vc*1.e5/velocity_unit*header[0]*np.linalg.norm(q)
        linear = amplitude(linear_rate,mode)/continuum
        exact = amplitude(exact_rate,mode)/continuum
        np.testing.assert_allclose(linear,prediction,rtol=1.e-5,atol=0.)
        curvature = linear_curvature(q,1./header[0],hbar_code,source,fb,db/dc)
        for key,term in (("kinetic",kinetic),("gravity",gravity)):
            value = amplitude(term,mode)/densities[1]
            curvature["exact_"+key] = float(value.real)
            curvature["quadrature_"+key] = float(value.imag)
        results.append(dict(mode=mode,phase_offset_rad=offset,wave_stencil_factor=float(transfer),
                            contrast_curvature_per_wave=curvature,
                            gas_minus_wave=relative_motion(q,vectors,factor,vb,vc,linear,exact),
                            expected_linear_rate_fraction=prediction,
                            linear_rate_fraction=float(linear.real),linear_rate_quadrature=float(linear.imag),
                            exact_rate_fraction=float(exact.real),exact_rate_quadrature=float(exact.imag),
                            transverse_wave_fraction=float(np.linalg.norm(transverse)),
                            expected_transverse_fraction=float(np.linalg.norm(stencil-transfer*direction)),
                            gas_over_wave_density=float((densities[0]/densities[1]).real),
                            gas_over_wave_velocity=float((projected[0]/projected[1]).real),
                            max_complex_relative_error=float(maximum)))
    return results


def native_readback(run, axion_mass_ev, *, modes=(), report_bands=False, mixed=False, coherent=False, signed=False):
    if signed:
        if coherent or mixed or axion_mass_ev != 1.e-22:
            raise ValueError("Signed readback requires the pure FDM transfer fixture")
        coherent = True
    if not np.isfinite(axion_mass_ev) or axion_mass_ev <= 0:
        raise ValueError("Expected a positive axion mass in eV")
    output = run / "output_00001"
    path = output / "data_00001.h5"
    info_keys = {"time", "unit_l", "unit_t", "nstep_coarse"}
    info = {}
    for line in (output / "info_00001.txt").read_text().splitlines():
        key, separator, value = line.partition("=")
        if separator and key.strip() in info_keys:
            info[key.strip()] = float(value.replace("D", "E"))
    if info.keys() != info_keys or info["nstep_coarse"] != 0 or min(info["unit_l"], info["unit_t"]) <= 0:
        raise ValueError("Expected recorded units for the initial, unevolved wave")

    header, delta = read_grafic(run / "ic/ic_deltac")
    velocity = []
    for axis in "xyz":
        component_header, component = read_grafic(run / f"ic/ic_velc{axis}")
        if component_header != header:
            raise ValueError("Density and velocity GRAFIC headers differ")
        velocity.append(component)
    cube, _, box, size = read_uniform_gravity_fields(path, ("psi_re", "psi_im"))
    with h5py.File(path, "r") as handle:
        attrs = handle["header"].attrs
        aexp, omega_m, omega_b, time = [float(np.asarray(attrs[key]).item()) for key in
                                       ("aexp", "omega_m", "omega_b", "time")]
    if ((size, size, size) != header[:3] or box != 1.
            or not np.isclose(aexp, header[7], rtol=1e-12, atol=0.)
            or not np.isclose(time, info["time"], rtol=1e-12, atol=1e-14)
            or not np.allclose([omega_m, omega_b], [header[8], header[11]], rtol=1e-7, atol=0.)):
        raise ValueError("Wave output and GRAFIC input do not share the same initial epoch and geometry")
    if not 0 < omega_b < omega_m or np.any(delta <= -1):
        raise ValueError("Invalid two-fluid density")
    velocity_unit_cgs = info["unit_l"] / info["unit_t"]
    header_velocity_unit_cgs = header[10] * header[3] * size * 1e5 / aexp
    if not np.isclose(velocity_unit_cgs, header_velocity_unit_cgs, rtol=5e-7, atol=0.):
        raise ValueError("Recorded velocity units disagree with the GRAFIC box")
    mass_g = axion_mass_ev * 1.602176634e-12 / (2.99792458e10)**2
    hbar_code = 1.0545718e-27 / (mass_g * info["unit_l"] * velocity_unit_cgs)
    velocity_code = np.asarray(velocity) * (1e5 / velocity_unit_cgs)
    phase = phase_reference(velocity_code, box / size, hbar_code)
    density = (1 - omega_b / omega_m) * (1 + delta)
    wave = cube[0] + 1j * cube[1]
    report = phase_metrics(wave, density, phase)
    if mixed or coherent:
        gas_header, gas_delta = read_grafic(run / "ic/ic_deltab")
        if gas_header != header or np.any(gas_delta <= -1):
            raise ValueError("Invalid gas density or mismatched GRAFIC header")
        contrasts = np.stack([gas_delta.ravel(), delta.ravel()])
        if np.linalg.matrix_rank(contrasts - contrasts.mean(axis=1, keepdims=True)) != 2:
            raise ValueError("Need independent gas and wave density perturbations")
        names = ("uold_1","uold_2","uold_3","uold_4") if coherent else ("uold_1",)
        hydro, _, _, _ = read_uniform_gravity_fields(path, names, group="hydro")
        gas = hydro[0]
        gas_ref = (omega_b / omega_m) * (1 + gas_delta)
        # The hydro reader may stage the scaled field in single precision.
        np.testing.assert_allclose(gas, gas_ref, rtol=5e-7, atol=0.)
        if coherent:
            report["coherent_modes"] = coherent_readback(run,header,gas,np.asarray(hydro[1:]),
                                                         wave,phase,velocity_unit_cgs,hbar_code,signed=signed)
        total = gas + abs(wave)**2
        target = gas_ref + density
        np.testing.assert_allclose(target.mean(), 1., rtol=0., atol=1e-7)
        residual = np.linalg.norm(total - target) / np.linalg.norm(target - target.mean())
        if not np.isfinite(residual) or residual > 1e-5:
            raise ValueError("Incorrect combined density contrast")
        report["initial_density"] = dict(
            gas_mean=float(gas.mean()), wave_mean=float(np.mean(abs(wave)**2)),
            total_mean=float(total.mean()), combined_error_over_contrast_l2=float(residual),
            maximum_gas_relative_error=float(np.max(abs(gas / gas_ref - 1))),
        )
    if modes:
        report["velocity_modes"] = mode_readback(wave, velocity_code, phase, box / size, hbar_code, modes)
    if report_bands:
        report["velocity_bands"] = velocity_bands(wave, velocity_code, phase, box / size, hbar_code)
    return dict(mesh=size, scale_factor=aexp, axion_mass_ev=axion_mass_ev, hbar_code=hbar_code, **report)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    parser.add_argument("axion_mass_ev", type=float)
    parser.add_argument("--mode", type=int, nargs=3, action="append", default=[])
    parser.add_argument("--velocity-bands", action="store_true", help="Also measure signed velocity and power in Fourier shells")
    parser.add_argument("--mixed", action="store_true", help="Check independent gas and wave densities")
    parser.add_argument("--coherent",action="store_true")
    parser.add_argument("--signed",action="store_true")
    args = parser.parse_args()
    report = native_readback(args.run, args.axion_mass_ev, modes=args.mode, report_bands=args.velocity_bands, mixed=args.mixed,coherent=args.coherent,signed=args.signed)
    print(json.dumps(report, indent=2, allow_nan=False))
