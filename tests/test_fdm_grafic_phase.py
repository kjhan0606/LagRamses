"""Check GRAFIC xyz ordering and signed phase recovery from a native-layout file."""

from pathlib import Path
import json
import tempfile
import unittest

import h5py
import numpy as np

from check_fdm_grafic_phase import relative_motion, density_curvature, density_rates, linear_curvature, native_readback, read_grafic
from check_grafic_zoom_reader import HEADER, record
from prepare_fdm_grafic_phase import prepare


def stage_fixture(run):
    size = 8
    redshift_scale, omega_m, omega_b, h0 = .5, .3125, .0625, 100.
    dx_mpc = .0125
    dx_code = 1. / size
    time_unit = 1e16
    velocity_unit = h0 * dx_mpc * size * 1e5 / redshift_scale
    length_unit = time_unit * velocity_unit
    mass_ev = 1e-22
    mass_g = mass_ev * 1.602176634e-12 / (2.99792458e10)**2
    hbar_code = 1.0545718e-27 / (mass_g * length_unit * velocity_unit)
    ijk = np.indices((size,) * 3)
    angles = np.pi / 2 * ijk
    delta = .125 * np.cos(angles[1])
    gas_delta = -.0625 * np.sin(angles[0])
    velocity_x, velocity_z = .25 * np.sin(angles[0]), -.5 * np.sin(angles[2])

    ic = run / "ic"
    ic.mkdir()
    header = HEADER.pack(size, size, size, dx_mpc, 0., 0., 0., redshift_scale, omega_m, 1.-omega_m, h0, omega_b)
    for name, values in (("deltab", gas_delta), ("deltac", delta), ("velcx", velocity_x), ("velcy", np.zeros_like(delta)), ("velcz", velocity_z)):
        with (ic / f"ic_{name}").open("wb") as handle:
            handle.write(record(header))
            for plane in values.T.astype("<f4"):
                handle.write(record(plane.tobytes()))

    amplitude = np.sqrt((1 - omega_b / omega_m) * (1 + delta))
    # Sinusoidal components with q=pi/2 have sin(q)=1 and D(q)=2.
    phase = -(dx_code / (2 * hbar_code)) * (1e5 / velocity_unit) * (
        .25 * np.cos(angles[0]) - .5 * np.cos(angles[2])
    )
    output = run / "output_00001"
    output.mkdir()
    (output / "info_00001.txt").write_text(f"nstep_coarse = 0\nunit_t = {time_unit}\nunit_l = {length_unit}\ntime = -1.\n")
    path = output / "data_00001.h5"
    parents = np.indices((size // 2,) * 3).reshape(3, -1).T
    child_bits = (np.arange(8)[:, None] >> np.arange(3)) % 2
    coordinates = (2 * parents[:, None] + child_bits).reshape(-1, 3)
    ordered = tuple(coordinates.T)
    with h5py.File(path, "w") as handle:
        header_group = handle.create_group("header")
        header_group.attrs.update(levelmin=3, nlevelmax=3, boxlen=1., aexp=redshift_scale,
                                  omega_m=omega_m, omega_b=omega_b, time=-1.)
        amr = handle.create_group("amr/level_3")
        amr["son_flag"] = np.zeros(size**3, dtype=int)
        for axis in range(3):
            amr[f"xg_{axis+1}"] = (parents[:, axis] + .5) / (size // 2)
        hydro = handle.create_group("hydro/level_3")
        hydro["uold_1"] = (omega_b / omega_m * (1 + gas_delta))[ordered]
        gravity = handle.create_group("gravity/level_3")
        wave = amplitude * np.exp(1j * (phase + .375))
        gravity["psi_re"], gravity["psi_im"] = wave.real[ordered], wave.imag[ordered]
    return path, mass_ev


class NativeGraficPhaseTest(unittest.TestCase):
    def test_equal_velocity_and_false_reversal(self):
        from fdm_phase_velocity_response import response
        for q in (np.array([0.,0.,np.pi/2]),2*np.pi*np.array([2.,-3.,6.])/32):
            direction = q/np.linalg.norm(q)
            phase = np.exp(.45j)
            rate = q@np.sin(q)/(q@q)
            for gas in (1.,.9):
                vectors = -1j*phase*np.array([gas*direction,response(q)@direction])
                out = relative_motion(q,vectors,phase,gas,1.,rate,rate+.02j)
                self.assertGreater(out["raw"]["parallel_kms"],0.)
                self.assertAlmostEqual(out["wave_nonlinear_rate_quadrature"],.02)
                self.assertAlmostEqual(out["matched_linear_rate_fraction"],(gas-1.)*rate)
                if gas==1.:
                    self.assertAlmostEqual(out["matched"]["vector_power_km2_s2"],0.)
                else:
                    self.assertLess(out["matched"]["parallel_kms"],0.)
                    self.assertLess(out["power_cross_km2_s2"],0.)
                with self.assertRaises(AssertionError):
                    relative_motion(q,vectors,phase,gas,1.,rate+.01,rate)

    def test_matching_phase_and_opposite_signed_velocity(self):
        with tempfile.TemporaryDirectory() as directory:
            run = Path(directory)
            path, mass = stage_fixture(run)
            report = native_readback(run, mass, modes=[(2, 0, 0), (0, 0, 2)], report_bands=True)
            for mode in report["velocity_modes"]:
                self.assertAlmostEqual(mode["signed_velocity_fraction"], .5, places=9)
                self.assertAlmostEqual(mode["quadrature_fraction"], 0., places=9)
            bands = report["velocity_bands"]
            self.assertEqual(sum(band["fourier_mode_count"] for band in bands), 8**3 - 1)
            self.assertIsNone(bands[0]["recovered_to_input_power"])
            occupied = bands[2]  # |k| is exactly half the axis Nyquist wavenumber.
            self.assertEqual(occupied["k_per_axis_nyquist_min_inclusive"], .5)
            self.assertAlmostEqual(occupied["recovered_to_input_power"], .25, places=9)
            self.assertAlmostEqual(occupied["in_phase_amplitude_over_input"], .5, places=9)
            self.assertLess(occupied["residual_l2_over_input_l2"], 1e-8)
            self.assertLess(report["relative_phase_l2"], 1e-9)
            self.assertGreater(report["largest_principal_neighbor_phase_rad"], 0.)
            with h5py.File(path, "r+") as handle:
                values = handle["gravity/level_3/psi_im"]
                values[:] *= -1.
            with self.assertRaisesRegex(ValueError, "Wrong signed FDM phase"):
                native_readback(run, mass)


    def test_mixed_density_rejects_wrong_gas_at_fixed_mass(self):
        with tempfile.TemporaryDirectory() as directory:
            run = Path(directory)
            path, mass = stage_fixture(run)
            summary = native_readback(run, mass, mixed=True)["initial_density"]
            self.assertAlmostEqual(summary["gas_mean"], .2)
            self.assertAlmostEqual(summary["wave_mean"], .8)
            self.assertAlmostEqual(summary["total_mean"], 1.)
            with h5py.File(path, "r+") as handle:
                gas = handle["hydro/level_3/uold_1"]
                gas[:] = np.roll(gas[:], 1)
            with self.assertRaises(AssertionError):
                native_readback(run, mass, mixed=True)

    def test_curvature_split(self):
        from check_fdm_wave_step import propagate
        rng = np.random.default_rng(341)
        n,h,dt = 8,.03,2.e-5
        psi = (1+rng.random((n,)*3))*np.exp(.3j*rng.normal(size=(n,)*3))
        phi = .01*rng.normal(size=psi.shape)
        kinetic,gravity = density_curvature(psi,phi,1/n,h)
        for potential,expected in ((phi,kinetic+gravity),(np.zeros_like(phi),kinetic)):
            forward = propagate(psi,potential,dt,h)
            reverse = propagate(psi.conj(),potential,dt,h).conj()
            derivative = (density_rates(forward,1/n,h)[0]-density_rates(reverse,1/n,h)[0])/(2*dt)
            np.testing.assert_allclose(derivative,expected,rtol=2.e-6,atol=1.e-5)
        np.testing.assert_allclose(density_curvature(psi.conj(),phi+1,1/n,h),
                                   [kinetic,gravity],atol=1.e-12)
        with self.assertRaises(ValueError):
            density_curvature(psi,phi*1j,1/n,h)

    def test_four_cell_curvature_reversal(self):
        from analyze_qumond_spherical_reference import periodic_poisson
        n = 16
        q = np.array([np.pi/2,0.,0.])
        h = 2/(n*q[0])**2
        pattern = np.cos(q[0]*np.indices((n,)*3)[0])
        contrast = 1.e-5*pattern
        wave = np.sqrt(.8*(1+contrast))
        phi = periodic_poisson(wave**2+.2,1/n)/(4*np.pi)
        terms = density_curvature(wave,phi,1/n,h)
        response = linear_curvature(q,1/n,h,1.,.2,0.)
        self.assertAlmostEqual(response["kinetic_fraction"],64/np.pi**4)
        self.assertAlmostEqual(response["continuum_total"],-.2)
        self.assertTrue(response["opposite_signs"])
        measured = [np.vdot(term,contrast)/np.vdot(contrast,contrast) for term in terms]
        np.testing.assert_allclose(measured,[response["grid_kinetic"],.8],rtol=1.e-9)
        self.assertGreater(sum(measured),0.)
        fine = linear_curvature(q/2,1/(2*n),h,1.,.2,0.)
        self.assertFalse(fine["opposite_signs"])
        self.assertLess(fine["grid_total"],0.)

    def test_link_flux_matches_kinetic_generator(self):
        from check_fdm_wave_step import propagate
        rng = np.random.default_rng(94)
        n,h,dt = 8,.03,1.e-5
        psi = (1+rng.random((n,)*3))*np.exp(.3j*rng.normal(size=(n,)*3))
        phi = .01*rng.normal(size=psi.shape)
        rate,linear = density_rates(psi,1/n,h)
        # Complex conjugation and real potential implement the reverse step.
        forward = abs(propagate(psi,phi,dt,h))**2
        backward = abs(propagate(psi.conj(),phi,dt,h))**2
        derivative = (forward-backward)/(2*dt*np.mean(abs(psi)**2))
        np.testing.assert_allclose(rate,derivative,rtol=1.e-7,atol=1.e-7)
        self.assertGreater(np.linalg.norm(rate-linear),.1)
        self.assertAlmostEqual(rate.sum(),0.,places=11)
        np.testing.assert_allclose(density_rates(psi.conj(),1/n,h)[0],-rate,atol=1.e-14)
        np.testing.assert_allclose(density_rates(psi*3j,1/n,h)[0],rate,atol=1.e-14)
        psi[0,0,0] = 0
        with self.assertRaises(ValueError):
            density_rates(psi,1/n,h)

    def test_joint_phase_and_momentum(self):
        self.check_joint(False)

    def test_signed_table_joint_phase_and_momentum(self):
        self.check_joint(True)

    def test_signed_oblique(self):
        self.check_joint(True,oblique=True)

    def check_joint(self,signed,oblique=False):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            if signed:
                from prepare_fdm_signed import prepare as signed_prepare
                table = root/"signed.npz"
                np.savez(table,schema="rar_signed_v1",z=19,H_km_s_Mpc=3300.,H0=67.,ombh2=.022,
                         fdmh2=.12,mass_eV=1e-22,k_Mpc_inv=2*np.pi*np.array([1.,8.])/(25/.67),
                         delta_baryon=[3.,-4.],delta_fdm=[-2.,1.],
                         v_newtonian_baryon=[1.,-4.],v_newtonian_fdm=[-2.,2.])
                signed_prepare(root,table,oblique=oblique)
                manifest = root/"signed_modes.json"
                data = json.loads(manifest.read_text())
                amps = data["amplitudes"]["velc"]
            else:
                prepare(root, coherent=True)
                amps = [-.001,.002]
            def field(name):
                return read_grafic(root/"ic"/("ic_"+name))[1]
            hdr,_ = read_grafic(root/"ic/ic_deltac")
            n = hdr[0]
            fb = hdr[11]/hdr[8]
            unit = hdr[10]*hdr[3]*n*1e5/hdr[7]
            length = hdr[3]*n*3.08e24*hdr[7]
            hbar = 1.0545718e-27/(1e-22*1.602176634e-12/(2.99792458e10)**2*length*unit)
            x,y,z = np.indices((n,)*3)
            phase = np.zeros_like(x,dtype=float)
            for k,j,angle,amp in ((1,x,.3,amps[0]),(8,z,-.7,amps[1])):
                q = 2*np.pi*k/n
                phase -= amp*np.cos(q*j+angle)*1e5/(unit*hbar*n*2*np.tan(q/2))
            if oblique:
                q = 2*np.pi*np.array([2,-3,6])/n
                angle = 2*np.pi*(2*x-3*y+6*z)/n + .45
                # Independent divergence and Laplacian eigenvalues.
                coeff = np.dot(np.sin(q),[2,-3,6])/7 / (2*np.sum(1-np.cos(q)))
                phase -= amps[2]*np.cos(angle)*coeff*1e5/(unit*hbar*n)
                np.testing.assert_allclose(field("velcy"),-3*amps[2]*np.sin(angle)/7,rtol=1.e-6)
            wave = np.sqrt((1-fb)*(1+field("deltac")))*np.exp(1j*phase)
            gas = fb*(1+field("deltab"))
            output = root/"output_00001"
            output.mkdir()
            (output/"info_00001.txt").write_text(
                f"nstep_coarse = 0\nunit_t = {length/unit}\nunit_l = {length}\ntime = -1.\n")
            path = output/"data_00001.h5"
            parents = np.indices((n//2,)*3).reshape(3,-1).T
            bits = (np.arange(8)[:,None] >> np.arange(3))%2
            order = tuple((2*parents[:,None]+bits).reshape(-1,3).T)
            with h5py.File(path,"w") as f:
                f.create_group("header").attrs.update(levelmin=5,nlevelmax=5,boxlen=1.,
                    aexp=hdr[7],omega_m=hdr[8],omega_b=hdr[11],time=-1.)
                amr = f.create_group("amr/level_5")
                amr["son_flag"] = np.zeros(n**3,dtype=int)
                for axis in range(3):
                    amr[f"xg_{axis+1}"] = (parents[:,axis]+.5)/(n//2)
                f["gravity/level_5/psi_re"] = wave.real[order]
                f["gravity/level_5/psi_im"] = wave.imag[order]
                f["hydro/level_5/uold_1"] = gas[order]
                for j,axis in enumerate("xyz",2):
                    f[f"hydro/level_5/uold_{j}"] = (gas*field("velb"+axis)*1e5/unit)[order]
            def read():
                modes = [(1,0,0),(0,0,8),(2,-3,6)] if oblique else []
                return native_readback(root,1e-22,coherent=not signed,signed=signed,
                                       modes=modes,report_bands=oblique)["coherent_modes"]
            rows = read()
            self.assertAlmostEqual(rows[1]["linear_rate_fraction"],2/np.pi,places=6)
            self.assertAlmostEqual(rows[1]["wave_stencil_factor"],.5)
            self.assertAlmostEqual(rows[1]["contrast_curvature_per_wave"]["kinetic_fraction"],64/np.pi**4)
            json.dumps(rows,allow_nan=False)
            for row in rows:
                self.assertAlmostEqual(row["linear_rate_fraction"],row["expected_linear_rate_fraction"],places=6)
                self.assertAlmostEqual(row["linear_rate_quadrature"],0.,places=6)
                slip = row["gas_minus_wave"]
                self.assertAlmostEqual(slip["matched"]["parallel_kms"],
                    slip["input_parallel_kms"]*row["wave_stencil_factor"],delta=1.e-9)
                self.assertAlmostEqual(slip["raw"]["vector_power_km2_s2"],
                    slip["matched"]["vector_power_km2_s2"]+slip["operator_mismatch"]["vector_power_km2_s2"]
                    +slip["power_cross_km2_s2"],delta=1.e-18)
            if oblique:
                self.assertEqual(rows[2]["mode"],(2,-3,6))
                self.assertAlmostEqual(rows[2]["wave_stencil_factor"],.7529793960909653)
                self.assertAlmostEqual(rows[2]["transverse_wave_fraction"],.06794951830896874)
                self.assertAlmostEqual(rows[2]["transverse_wave_fraction"],rows[2]["expected_transverse_fraction"])
                data["vectors"][2][1] = 3
                manifest.write_text(json.dumps(data))
                with self.assertRaises(AssertionError):
                    read()
                data["vectors"][2][1] = -3
            if signed:
                data["amplitudes"]["velb"][1] *= -1
                manifest.write_text(json.dumps(data))
                with self.assertRaises(AssertionError):
                    read()
                data["amplitudes"]["velb"][1] *= -1
                manifest.write_text(json.dumps(data))
            for row,d,v in zip(rows,(-1.5,-4.) if signed else (.8,.4),(-.5,-2.) if signed else (.6,.25)):
                self.assertAlmostEqual(row["gas_over_wave_density"],d,places=6)
                self.assertAlmostEqual(row["gas_over_wave_velocity"]*row["wave_stencil_factor"],v,places=6)
            with h5py.File(path,"r+") as f:
                f["hydro/level_5/uold_4"][:] *= -1
            with self.assertRaises(AssertionError):
                read()

    def test_mixed_generator_separates_modes(self):
        with tempfile.TemporaryDirectory() as directory:
            run = Path(directory)
            prepare(run, mixed=True)
            gas, wave, legacy = [read_grafic(run / "ic" / name)[1]
                                 for name in ("ic_deltab", "ic_deltac", "ic_delta")]
            fb = .0493017 / .315
            np.testing.assert_allclose(legacy, fb * gas + (1 - fb) * wave, atol=5e-9)
            self.assertEqual(np.argmax(abs(np.fft.rfft(gas[0, :, 0]))), 2)
            self.assertEqual(np.argmax(abs(np.fft.rfft(wave[:, 0, 0]))), 3)

    def test_native_stage_writes_legacy_and_two_fluid_fields(self):
        with tempfile.TemporaryDirectory() as directory:
            run = Path(directory)
            prepare(run)
            expected_shape = (32, 32, 32)
            parsed = [read_grafic(path) for path in (run / "ic").glob("ic_*")]
            self.assertEqual(len(parsed), 12)
            self.assertTrue(all(header == parsed[0][0] and field.shape == expected_shape
                                for header, field in parsed))
            for axis, name, frequency, amplitude in ((0, "velcx", 1, .001), (2, "velcz", 8, -.002)):
                header, values = read_grafic(run / "ic" / f"ic_{name}")
                mode = [0, 0, 0]
                mode[axis] = frequency
                observed = np.fft.fftn(values)[tuple(mode)] / values.size
                np.testing.assert_allclose(observed, amplitude / (2j), rtol=1e-7, atol=1e-12)


if __name__ == "__main__":
    unittest.main()
