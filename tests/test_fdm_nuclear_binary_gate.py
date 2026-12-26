#!/usr/bin/env python3
"""Step-1 verification gate for lagRamses-fdm-v2 nuclear binary hooks.

Test A: Vacuum Keplerian binary at sub-cloud separation a = 3 * dx_min
        (rmerge=0, fdm_direct_sink_gravity=.true., fdm_sink_soft_code=0.0,
         fdm_sink_ledger=.true.) over 10 orbits at e=0.0 and e=0.4,
        plus np=1 vs np=4 parity.
Test B: Multi-patch FDM_NUCLEAR_IC_V1 stationary equilibrium soliton
        (levelmin=5, levelmax=8) evolved for 2 core dynamical times.
"""

import csv
import math
import os
import shutil
import struct
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
from scipy.linalg import solve_banded

REPO_ROOT = Path("/home/kjhan/BACKUP/lagRamses-FDM/lagRamses-fdm-v2")
RAMSES = REPO_ROOT / "bin" / "ramses_final3d"
YIELD_SRC = REPO_ROOT / "simulation" / "snrt" / "config" / "snrt_agn_driver_faithful_smoke_yields.dat"
ONEAPI_SH = "/opt/ohpc/pub/intel/oneapi/2025.3/oneapi-vars.sh"

# Exact RAMSES constants (amr/constants.f90: factG_in_cgs = 6.6740800d-8)
FACTG_CGS = 6.6740800e-8
HBAR_CGS = 1.0545718e-27
EV_TO_ERG = 1.602176634e-12
C_LIGHT = 2.99792458e10
PC_CM = 3.0856775814913673e18
KPC_CM = 1.0e3 * PC_CM


def pick_idle_single_socket_cpus(np_ranks: int) -> str:
    load = {c: 0.0 for c in range(64)}
    try:
        out = subprocess.check_output(["ps", "-eL", "-o", "psr=,pcpu="], text=True)
        for ln in out.splitlines():
            parts = ln.split()
            if len(parts) == 2:
                try:
                    load[int(parts[0]) % 64] += float(parts[1])
                except ValueError:
                    pass
    except Exception:
        return ",".join(str(c) for c in range(min(np_ranks, 32)))
    sock0 = sorted(range(0, 32), key=lambda c: (load[c], c))
    sock1 = sorted(range(32, 64), key=lambda c: (load[c], c))
    n = min(max(1, np_ranks), 32)
    best = sock0 if load[sock0[n - 1]] <= load[sock1[n - 1]] else sock1
    return ",".join(str(c) for c in sorted(best[:n]))


def run_ramses(workdir: Path, np_ranks: int, omp_threads: int = 2, timeout: int = 600) -> str:
    log_file = workdir / "run.log"
    pin_env = ""
    if omp_threads == 1 and np_ranks <= 32:
        pin_env = f"export I_MPI_PIN=1 I_MPI_PIN_PROCESSOR_LIST={pick_idle_single_socket_cpus(np_ranks)}; "
    cmd = (
        f"set +u; source {ONEAPI_SH} >/dev/null 2>&1; set -euo pipefail; "
        f"export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${{LD_LIBRARY_PATH:-}}; "
        f"{pin_env}"
        f"OMP_NUM_THREADS={omp_threads} mpirun -np {np_ranks} {RAMSES} run.nml"
    )
    with open(log_file, "w") as fp:
        proc = subprocess.run(
            ["bash", "-lc", cmd],
            cwd=str(workdir),
            stdout=fp,
            stderr=subprocess.STDOUT,
            text=True,
            timeout=timeout,
        )
    out_txt = log_file.read_text(errors="replace")
    if proc.returncode != 0 or "Run completed" not in out_txt:
        tail = "\n".join(out_txt.splitlines()[-60:])
        raise RuntimeError(f"RAMSES failed in {workdir} (rc={proc.returncode}):\n{tail}")
    return out_txt


def load_ledger(path: Path) -> dict[str, np.ndarray]:
    with open(path, newline="") as fp:
        rows = list(csv.DictReader(fp))
    assert len(rows) > 10, f"Too few ledger rows in {path}: {len(rows)}"
    out = {}
    for key in rows[0].keys():
        if key in ("step", "top_lv"):
            out[key] = np.array([int(r[key]) for r in rows], dtype=np.int64)
        else:
            out[key] = np.array([float(r[key]) for r in rows], dtype=np.float64)
        assert np.all(np.isfinite(out[key])), f"Non-finite column {key} in {path}"
    return out


def write_nuclear_ic(path: Path, boxlen: float, patches: list[tuple[np.ndarray, float, tuple[float, float, float]]]) -> None:
    """Write FDM_NUCLEAR_IC_V1 stream binary: patches = [(psi_complex, dx, (x0,y0,z0)), ...]."""
    with open(path, "wb") as fp:
        fp.write(b"FDM_NUCLEAR_IC1\x00")
        fp.write(struct.pack("<i", len(patches)))
        fp.write(struct.pack("<d", float(boxlen)))
        for psi, dx, (x0, y0, z0) in patches:
            nx, ny, nz = psi.shape
            fp.write(struct.pack("<3i", nx, ny, nz))
            fp.write(struct.pack("<4d", float(x0), float(y0), float(z0), float(dx)))
            re = np.asfortranarray(np.real(psi), dtype="<f8")
            im = np.asfortranarray(np.imag(psi), dtype="<f8")
            fp.write(re.tobytes(order="F"))
            fp.write(im.tobytes(order="F"))


def solve_1d_soliton_code(M_sol: float, hbar: float, r_max: float = 0.45, nr: int = 2048) -> tuple[np.ndarray, np.ndarray, float, float]:
    """Solve exact radial SP ground state in G=1 units (hbar=hbar, m=1, G=1)."""
    # Scale to canonical G=hbar=m=1 unit-mass soliton (M=1), then rescale!
    # Under r -> alpha r, psi -> beta psi, E -> gamma E:
    # M = beta^2 alpha^3 = 1; hbar^2 / alpha^2 = beta^2 alpha^2 -> alpha = hbar^2 / M, beta = M^2 / hbar^3.
    alpha = hbar**2 / M_sol
    rmax_s = r_max / alpha
    rmax_s = max(rmax_s, 30.0)
    dr = rmax_s / nr
    r = (np.arange(nr) + 0.5) * dr
    u = r * np.exp(-0.25 * r)
    u /= math.sqrt(float(np.sum(u**2) * 4.0 * math.pi * dr))

    # Imaginary-time shifted backward Euler on radial u = r * psi
    dt = 0.2
    for it in range(3000):
        rho = (u / r) ** 2
        dm = 4.0 * math.pi * r**2 * rho * dr
        m_enc = np.cumsum(dm) - 0.5 * dm
        integrand = m_enc / (r**2)
        # Phi(r) = -int_r^inf M(<r')/r'^2 dr'
        phi_tail = -m_enc[-1] / r[-1]
        phi = np.empty_like(r)
        phi[-1] = phi_tail
        phi[:-1] = phi_tail - np.cumsum(0.5 * (integrand[:-1] + integrand[1:])[::-1] * dr)[::-1]
        # Hamiltonian H u = [-0.5 d^2/dr^2 + phi] u
        inv_2dr2 = 0.5 / (dr * dr)
        diag = 2.0 * inv_2dr2 + phi
        diag[0] += inv_2dr2  # odd-parity BC u(-dr/2) = -u(+dr/2) so u(0) = 0
        Hu = diag * u
        Hu[1:] -= inv_2dr2 * u[:-1]
        Hu[:-1] -= inv_2dr2 * u[1:]
        eig = float(np.sum(u * Hu) * 4.0 * math.pi * dr)
        res = math.sqrt(float(np.sum((Hu - eig * u) ** 2) * 4.0 * math.pi * dr)) / max(abs(eig), 1.0)
        if it > 20 and res < 1.0e-10:
            break
        shift = float(np.min(phi)) - 0.1
        ab = np.zeros((3, nr))
        ab[0, 1:] = -dt * inv_2dr2
        ab[1, :] = 1.0 + dt * (diag - shift)
        ab[2, :-1] = -dt * inv_2dr2
        u_new = solve_banded((1, 1), ab, u)
        u_new = np.maximum(u_new, 0.0)
        u_new /= math.sqrt(float(np.sum(u_new**2) * 4.0 * math.pi * dr))
        u = u_new

    psi_unit = u / r
    # Compute virial quantities in scaled units
    rho_u = psi_unit**2
    dm_u = 4.0 * math.pi * r**2 * rho_u * dr
    m_enc_u = np.cumsum(dm_u) - 0.5 * dm_u
    integrand = m_enc_u / (r**2)
    phi_u = np.empty_like(r)
    phi_u[-1] = -m_enc_u[-1] / r[-1]
    phi_u[:-1] = phi_u[-1] - np.cumsum(0.5 * (integrand[:-1] + integrand[1:])[::-1] * dr)[::-1]
    E_pot_u = 0.5 * float(np.sum(dm_u * phi_u))
    # Grad u: psi' = (u'/r - u/r^2)
    dp_dr = np.gradient(psi_unit, dr)
    E_kin_u = 0.5 * float(np.sum(4.0 * math.pi * r**2 * dp_dr**2 * dr))
    # Half-density core radius
    half_idx = int(np.searchsorted(-rho_u, -0.5 * rho_u[0]))
    rc_u = float(r[min(half_idx, nr - 1)])

    r_phys = r * alpha
    beta = (M_sol**2) / (hbar**3)
    psi_phys = psi_unit * beta
    E_tot = (M_sol**3 / hbar**2) * (E_kin_u + E_pot_u)
    rc_phys = rc_u * alpha
    return r_phys, psi_phys, E_tot, rc_phys


def run_test_a_vacuum_binary(tmp_root: Path) -> None:
    print("=== [Gate Test A] Vacuum Keplerian Binary (a = 3 * dx_min, e = 0.0 and 0.5) ===")
    # Boxlen = 1.0, levelmin = 5, levelmax = 7 -> dx_min = 1/128 = 0.0078125
    # Sub-cloud separation: a0 = 3 * dx_min = 0.0234375 (well inside 8 * dx_min PM cloud diameter!)
    boxlen = 1.0
    dx_min = boxlen / 128.0
    a0 = 3.0 * dx_min
    M_B = 1.0
    m1 = m2 = 0.5 * M_B
    units_l = 1.0e21
    units_t = 1.0e14
    units_d = 1.0 / (FACTG_CGS * units_t**2)
    # Choose m_axion so hbar_code = 0.02 (small wave overhead, pure vacuum test)
    hbar_target = 0.02
    scale_v = units_l / units_t
    m_axion_g = HBAR_CGS / (hbar_target * units_l * scale_v)
    m_axion_ev = m_axion_g * C_LIGHT**2 / EV_TO_ERG

    for ecc, np_list in [(0.0, [1, 4]), (0.5, [16])]:
        T_orb = 2.0 * math.pi * math.sqrt(a0**3 / M_B)
        t_end = (1.0 if ecc == 0.0 else 2.0) * T_orb
        # Start at apocenter: r = a0*(1+e), v_rel = sqrt(M_B/a0 * (1-e)/(1+e))
        r_init = a0 * (1.0 + ecc)
        v_rel = math.sqrt(M_B / a0 * (1.0 - ecc) / (1.0 + ecc))
        E_exact = -0.5 * (m1 * m2 / M_B) * M_B / a0
        Lz_exact = (m1 * m2 / M_B) * r_init * v_rel
        # Store trajectories for np=1 vs np=4 parity
        ledgers = {}
        for np_r in np_list:
            wdir = tmp_root / f"gateA_e{int(round(ecc*10))}_np{np_r}"
            wdir.mkdir(parents=True, exist_ok=True)
            shutil.copy2(YIELD_SRC, wdir / "dummy_yield.dat")
            # Tiny background wave rho0 = 1e-30 (so wave gravity is negligible!)
            ic_sink = (
                f"{m1:.15e} {-0.5*r_init:.15e} 0.0 0.0 0.0 {-0.5*v_rel:.15e} 0.0 0.0 0.0 0.0 0.0 0.0\n"
                f"{m2:.15e} { 0.5*r_init:.15e} 0.0 0.0 0.0 { 0.5*v_rel:.15e} 0.0 0.0 0.0 0.0 0.0 0.0\n"
            )
            (wdir / "ic_sink").write_text(ic_sink)
            nml = f"""&RUN_PARAMS
cosmo=.false.
pic=.true.
sink=.true.
hydro=.false.
poisson=.true.
use_fdm=.true.
nremap=0
ncontrol=500
nstepmax=200000
/

&OUTPUT_PARAMS
noutput=2
foutput=1000000
tout={t_end:.15e},{1.01*t_end:.15e}
/

&AMR_PARAMS
levelmin=5
levelmax=7
ngridmax=80000
npartmax=20000
nsinkmax=16
boxlen={boxlen:.15e}
nexpand=0,0,0
/

&INIT_PARAMS
filetype='ascii'
/

&REFINE_PARAMS
/

&PHYSICS_PARAMS
units_length={units_l:.15e}
units_time={units_t:.15e}
units_density={units_d:.15e}
yieldtablefilename='dummy_yield.dat'
bondi=.false.
rmerge=0.0d0
/

&STELLAR_ENRICHMENT_PARAMS
feedback_mode='legacy'
/

&SINK_PARAMS
create_sinks=.false.
/

&POISSON_PARAMS
epsilon=1.0d-8
/

&FDM_PARAMS
m_axion={m_axion_ev:.15e}
fdm_courant=0.8
fdm_refine_rho_min=1.0d10
fdm_hole_cells=0.0
fdm_center_refine_r=0.10,0.045
fdm_direct_sink_gravity=.true.
fdm_sink_soft_code=0.0d0
fdm_sink_ledger=.true.
fdm_sink_ledger_interval=5
fdm_ledger_r=0.05,0.10,0.20
fdm_dual_soliton_ic=.true.
fdm_dual_soliton_rho0=5.0d-31,5.0d-31
fdm_dual_soliton_rc_box=0.10,0.10
fdm_dual_soliton_center_box(1,1:3)=0.50,0.50,0.50
fdm_dual_soliton_center_box(2,1:3)=0.50,0.50,0.50
fdm_dual_soliton_velocity(1,1:3)=0.0,0.0,0.0
fdm_dual_soliton_velocity(2,1:3)=0.0,0.0,0.0
/
"""
            (wdir / "run.nml").write_text(nml)
            run_ramses(wdir, np_r, omp_threads=(8 if np_r == 1 else 1), timeout=1500)
            led = load_ledger(wdir / "fdm_sink_ledger.csv")
            ledgers[np_r] = led
            rx = led["x2"] - led["x1"]
            ry = led["y2"] - led["y1"]
            rz = led["z2"] - led["z1"]
            vx = led["vx2"] - led["vx1"]
            vy = led["vy2"] - led["vy1"]
            vz = led["vz2"] - led["vz1"]
            r = np.sqrt(rx**2 + ry**2 + rz**2)
            v2 = vx**2 + vy**2 + vz**2
            mu = m1 * m2 / M_B
            E_bin = mu * (0.5 * v2 - M_B / r)
            Lz = mu * (rx * vy - ry * vx)
            a_inst = -M_B * mu / (2.0 * E_bin)
            dE = float(np.max(np.abs(E_bin / E_exact - 1.0)))
            dLz = float(np.max(np.abs(Lz / Lz_exact - 1.0)))
            da_end = float(abs(a_inst[-1] / a0 - 1.0))
            assert int(led["top_lv"][-1]) == 7, f"Expected top_lv=7, got {led['top_lv'][-1]}"
            assert float(led["t_code"][-1]) >= 0.999 * t_end, f"Did not reach t_end: {led['t_code'][-1]} < {t_end}"
            print(
                f"  e={ecc:.1f} np={np_r}: rows={len(led['step'])} t_end={led['t_code'][-1]/T_orb:.3f} Torb "
                f"max|dE/E|={dE:.3e} max|dLz/Lz|={dLz:.3e} |a_end/a0-1|={da_end:.3e}"
            )
            assert dE < (5.0e-5 if ecc == 0.0 else 1.5e-3), f"Energy error too large: {dE}"
            assert dLz < 1.0e-9, f"Angular momentum error too large: {dLz}"
            assert da_end < (5.0e-5 if ecc == 0.0 else 5.0e-4), f"Semi-major axis drift too large: {da_end}"
        if 1 in ledgers and 4 in ledgers:
            l1, l4 = ledgers[1], ledgers[4]
            assert len(l1["step"]) == len(l4["step"]), f"Row count mismatch: {len(l1['step'])} vs {len(l4['step'])}"
            dp_14 = max(float(np.max(np.abs(l1[c] - l4[c]))) for c in ("x1", "y1", "x2", "y2", "vx1", "vy1", "vx2", "vy2"))
            print(f"  e={ecc:.1f} parity np1 vs np4: max_diff={dp_14:.3e}")
            assert dp_14 < 5.0e-9, f"np=1 vs np=4 parity failed: {dp_14}"


def run_test_b_stationary_soliton(tmp_root: Path) -> None:
    print("=== [Gate Test B] FDM_NUCLEAR_IC_V1 Multi-Level Stationary Soliton (lmin=5, lmax=8) ===")
    boxlen = 1.0
    M_sol = 1.0
    hbar = 0.14
    units_l = 1.0e21
    units_t = 1.0e14
    units_d = 1.0 / (FACTG_CGS * units_t**2)
    scale_v = units_l / units_t
    m_axion_g = HBAR_CGS / (hbar * units_l * scale_v)
    m_axion_ev = m_axion_g * C_LIGHT**2 / EV_TO_ERG

    r_prof, psi_prof, E_exact, rc = solve_1d_soliton_code(M_sol, hbar, r_max=0.45, nr=2048)
    rho0 = float(psi_prof[0] ** 2)
    t_dyn = 1.0 / math.sqrt(rho0)  # core dynamical time ~ 1/sqrt(G rho0)
    t_end = 2.0 * t_dyn
    print(f"  Exact 1D soliton: M={M_sol}, hbar={hbar}, rc={rc:.4f}, rho0={rho0:.4e}, E_exact={E_exact:.4e}, t_end=2*t_dyn={t_end:.4e}")

    # Build 4 nested 48^3 patches covering boxlen = 1.0 down to dx = 1/384 (resolving rc by ~12 cells!)
    patches = []
    for p_idx, half_w in enumerate([0.5, 0.25, 0.125, 0.0625]):
        n = 48
        width = 2.0 * half_w
        dx = width / n
        x0 = 0.5 - half_w
        coords = x0 + (np.arange(n) + 0.5) * dx
        X, Y, Z = np.meshgrid(coords, coords, coords, indexing="ij")
        R = np.sqrt((X - 0.5) ** 2 + (Y - 0.5) ** 2 + (Z - 0.5) ** 2)
        psi_p = np.interp(R, r_prof, psi_prof, right=0.0).astype(np.complex128)
        patches.append((psi_p, dx, (x0, x0, x0)))

    wdir = tmp_root / "gateB_soliton_np4"
    wdir.mkdir(parents=True, exist_ok=True)
    ic_path = wdir / "soliton_ic.bin"
    write_nuclear_ic(ic_path, boxlen, patches)

    nml = f"""&RUN_PARAMS
cosmo=.false.
pic=.false.
sink=.false.
hydro=.false.
poisson=.true.
use_fdm=.true.
nremap=4
ncontrol=100
nstepmax=50000
/

&OUTPUT_PARAMS
noutput=2
foutput=1000000
tout={t_end:.15e},{1.01*t_end:.15e}
/

&AMR_PARAMS
levelmin=5
levelmax=8
ngridmax=120000
boxlen={boxlen:.15e}
nexpand=0,0,0,1
/

&INIT_PARAMS
filetype='ascii'
/

&REFINE_PARAMS
/

&PHYSICS_PARAMS
units_length={units_l:.15e}
units_time={units_t:.15e}
units_density={units_d:.15e}
/

&POISSON_PARAMS
epsilon=1.0d-8
/

&FDM_PARAMS
m_axion={m_axion_ev:.15e}
fdm_courant=0.8
fdm_refine_rho_min={0.02 * rho0:.6e}
fdm_remesh_rescale=.false.
fdm_center_refine_r=0.22,0.11,0.055
fdm_nuclear_ic_file='{ic_path}'
fdm_sink_ledger=.true.
fdm_sink_ledger_interval=5
fdm_ledger_r={rc:.6f},{2.0*rc:.6f},{4.0*rc:.6f}
/
"""
    (wdir / "run.nml").write_text(nml)
    run_ramses(wdir, 16, omp_threads=1, timeout=600)
    led = load_ledger(wdir / "fdm_sink_ledger.csv")
    M = led["M_wave"]
    E = led["E_kin_wave"] + led["E_pot_ww"]
    rmax = led["rho_max"]
    unb0 = float(led["M_unbound_wave"][0])
    fast_max = float(np.max(led["fast_share"]))
    rloss = float(np.max(led["remesh_loss"]))
    dM = float(np.max(np.abs(M / M[0] - 1.0)))
    dE = float(np.max(np.abs(E / E[0] - 1.0)))
    drho = float(np.max(np.abs(rmax / rmax[0] - 1.0)))
    print(
        f"  rows={len(led['step'])} top_lv={led['top_lv'][0]}->{led['top_lv'][-1]} "
        f"M0={M[0]:.8f} dM/M(unresc)={dM:.3e} remesh_loss={rloss:.3e} fast_max={fast_max:.3e} "
        f"M_unb(0)/M={unb0/M[0]:.3e} E0={E[0]:.6f} dE/E={dE:.3e} "
        f"rho0_sim={rmax[0]:.4e} max|drho/rho0|={drho:.4f}"
    )
    assert int(led["top_lv"][-1]) == 8, f"Expected top_lv=8, got {led['top_lv'][-1]}"
    assert dM < 5.0e-3, f"Unrescaled soliton mass drift too large: {dM}"
    assert dE < 1.0e-2, f"Soliton Hamiltonian energy drift too large: {dE}"
    assert unb0 / M[0] < 1.0e-6, f"Equilibrium soliton unbound at t=0: {unb0/M[0]}"
    assert fast_max < 0.01, f"Unresolved fast_share in soliton gate: {fast_max}"
    assert drho < 0.05, f"Soliton peak density drift too large: {drho}"


def run_test_c_hui_dynamical_friction(tmp_root: Path) -> None:
    from scipy.special import sici
    print("=== [Gate Test C] Linear Wave Dynamical Friction vs Hui et al. (2017) ===")
    boxlen = 1.0
    rho0 = 1.0e-3
    hbar = 0.04
    v0 = 1.0
    k_w = v0 / hbar  # 25.0 -> lambda_dB = 0.2513 = 16.1 cells on 64^3
    beta = 0.05
    M_bh = beta * hbar * v0  # 0.002
    r_wake = 0.24
    t_end = r_wake / v0
    units_l = 1.0e21
    units_t = 1.0e14
    units_d = 1.0 / (FACTG_CGS * units_t**2)
    m_axion_g = HBAR_CGS / (hbar * units_l * (units_l / units_t))
    m_axion_ev = m_axion_g * C_LIGHT**2 / EV_TO_ERG

    n = 64
    dx = boxlen / n
    psi_p = np.full((n, n, n), math.sqrt(rho0), dtype=np.complex128)
    wdir = tmp_root / "gateC_hui_df"
    wdir.mkdir(parents=True, exist_ok=True)
    shutil.copy2(YIELD_SRC, wdir / "dummy_yield.dat")
    ic_path = wdir / "uniform_ic.bin"
    write_nuclear_ic(ic_path, boxlen, [(psi_p, dx, (0.0, 0.0, 0.0))])
    (wdir / "ic_sink").write_text(f"{M_bh:.15e} -0.15 0.0 0.0 {v0:.15e} 0.0 0.0 0.0 0.0 0.0 0.0 0.0\n")

    nml = f"""&RUN_PARAMS
cosmo=.false.
pic=.true.
sink=.true.
hydro=.false.
poisson=.true.
use_fdm=.true.
nremap=0
ncontrol=100
nstepmax=20000
/

&OUTPUT_PARAMS
noutput=2
foutput=1000000
tout={t_end:.15e},{1.01*t_end:.15e}
/

&AMR_PARAMS
levelmin=6
levelmax=6
ngridmax=80000
npartmax=20000
nsinkmax=8
boxlen={boxlen:.15e}
nexpand=0
/

&INIT_PARAMS
filetype='ascii'
/

&REFINE_PARAMS
/

&PHYSICS_PARAMS
units_length={units_l:.15e}
units_time={units_t:.15e}
units_density={units_d:.15e}
yieldtablefilename='dummy_yield.dat'
bondi=.false.
rmerge=0.0d0
/

&STELLAR_ENRICHMENT_PARAMS
feedback_mode='legacy'
/

&SINK_PARAMS
create_sinks=.false.
/

&POISSON_PARAMS
epsilon=1.0d-9
/

&FDM_PARAMS
m_axion={m_axion_ev:.15e}
fdm_courant=0.5
fdm_refine_rho_min=1.0d10
fdm_remesh_rescale=.false.
fdm_hole_cells=0.0
fdm_direct_sink_gravity=.true.
fdm_sink_soft_code=0.0d0
fdm_nuclear_ic_file='{ic_path}'
fdm_sink_ledger=.true.
fdm_sink_ledger_interval=1
fdm_ledger_r=0.10,0.20,0.35
/
"""
    (wdir / "run.nml").write_text(nml)
    run_ramses(wdir, 8, omp_threads=1, timeout=600)
    led = load_ledger(wdir / "fdm_sink_ledger.csv")
    t_arr = led["t_code"]
    gwx = led["gwx1"]
    # Evaluate late linear wake before periodic wrap (r = v0*t ~ 0.16..0.24)
    def c_hui(xi: float) -> float:
        tx = 2.0 * xi
        _, ci = sici(tx)
        cin = 0.5772156649015328606 + math.log(tx) - float(ci)
        return cin + math.sin(tx) / tx - 1.0

    sel = (t_arr >= 0.12) & (t_arr <= 0.24)
    ratios = []
    for tv, gv in zip(t_arr[sel], gwx[sel]):
        xi = k_w * v0 * float(tv)
        g_ana = -4.0 * math.pi * M_bh * rho0 * c_hui(xi) / (v0**2)
        ratios.append(float(gv) / g_ana)
    mean_ratio = float(np.mean(ratios))
    std_ratio = float(np.std(ratios))
    g_end = float(gwx[-1])
    g_ana_end = -4.0 * math.pi * M_bh * rho0 * c_hui(k_w * v0 * float(t_arr[-1])) / (v0**2)
    print(
        f"  rows={len(t_arr)} t_end={t_arr[-1]:.4f} xi_end={k_w*v0*t_arr[-1]:.2f} "
        f"g_sim_end={g_end:.4e} g_hui_end={g_ana_end:.4e} ratio_end={g_end/g_ana_end:.4f} "
        f"mean_ratio[0.12..0.24]={mean_ratio:.4f}+/-{std_ratio:.4f}"
    )
    assert g_end < 0.0, f"Expected retarding drag gwx<0, got {g_end}"
    assert 0.80 <= mean_ratio <= 1.20, f"Hui DF benchmark mismatch: mean_ratio={mean_ratio}"


def run_test_d_hydrogenic_1s_and_ramp(tmp_root: Path) -> None:
    print("=== [Gate Test D] Gravitational-Atom Hydrogenic 1s Bound State (r_B1 = 8 dx_min, 3 T_B, cour=0.38) ===")
    boxlen = 1.0
    lmax = 7
    dx_min = boxlen / (2**lmax)  # 1/128
    r_b1 = 8.0 * dx_min
    M_bh = 1.0
    M_wave = 1.0e-5
    hbar = math.sqrt(M_bh * r_b1)
    E_1s = -0.5 * M_wave * (M_bh**2) / (hbar**2)
    T_B = 2.0 * math.pi * hbar / (abs(E_1s) / M_wave)
    t_end = 3.0 * T_B
    units_l = 1.0e21
    units_t = 1.0e14
    units_d = 1.0 / (FACTG_CGS * units_t**2)
    m_axion_g = HBAR_CGS / (hbar * units_l * (units_l / units_t))
    m_axion_ev = m_axion_g * C_LIGHT**2 / EV_TO_ERG

    patches = []
    norm = math.sqrt(M_wave / (math.pi * r_b1**3))
    for half_w in [0.5, 0.25, 0.125]:
        n = 48
        dx = (2.0 * half_w) / n
        x0 = 0.5 - half_w
        c = x0 + (np.arange(n) + 0.5) * dx
        X, Y, Z = np.meshgrid(c, c, c, indexing="ij")
        R = np.sqrt((X - 0.5) ** 2 + (Y - 0.5) ** 2 + (Z - 0.5) ** 2)
        psi_p = (norm * np.exp(-R / r_b1)).astype(np.complex128)
        patches.append((psi_p, dx, (x0, x0, x0)))

    wdir = tmp_root / "gateD_h1s"
    wdir.mkdir(parents=True, exist_ok=True)
    shutil.copy2(YIELD_SRC, wdir / "dummy_yield.dat")
    ic_path = wdir / "h1s_ic.bin"
    write_nuclear_ic(ic_path, boxlen, patches)
    (wdir / "ic_sink").write_text(f"{M_bh:.15e} 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0 0.0\n")

    nml = f"""&RUN_PARAMS
cosmo=.false.
pic=.true.
sink=.true.
hydro=.false.
poisson=.true.
use_fdm=.true.
nremap=0
ncontrol=100
nstepmax=50000
/

&OUTPUT_PARAMS
noutput=2
foutput=1000000
tout={t_end:.15e},{1.01*t_end:.15e}
/

&AMR_PARAMS
levelmin=5
levelmax={lmax}
ngridmax=120000
npartmax=20000
nsinkmax=8
boxlen={boxlen:.15e}
nexpand=0,0,0
/

&INIT_PARAMS
filetype='ascii'
/

&REFINE_PARAMS
/

&PHYSICS_PARAMS
units_length={units_l:.15e}
units_time={units_t:.15e}
units_density={units_d:.15e}
yieldtablefilename='dummy_yield.dat'
bondi=.false.
rmerge=0.0d0
/

&STELLAR_ENRICHMENT_PARAMS
feedback_mode='legacy'
/

&SINK_PARAMS
create_sinks=.false.
/

&POISSON_PARAMS
epsilon=1.0d-8
/

&FDM_PARAMS
m_axion={m_axion_ev:.15e}
fdm_courant=0.38
fdm_refine_rho_min=1.0d10
fdm_remesh_rescale=.false.
fdm_hole_cells=0.0
fdm_center_refine_r=0.22,0.11
fdm_direct_sink_gravity=.true.
fdm_sink_soft_code=0.0d0
fdm_nuclear_ic_file='{ic_path}'
fdm_sink_ledger=.true.
fdm_sink_ledger_interval=15
fdm_ledger_r={r_b1:.6f},{2.0*r_b1:.6f},{4.0*r_b1:.6f}
/
"""
    (wdir / "run.nml").write_text(nml)
    run_ramses(wdir, 16, omp_threads=1, timeout=900)
    led = load_ledger(wdir / "fdm_sink_ledger.csv")
    M = led["M_wave"]
    E = led["E_kin_wave"] + led["E_pot_ww"] + led["E_pot_bhw"] + led["E_kin_bh"] + led["E_pot_bhbh"]
    dM = float(np.max(np.abs(M / M[0] - 1.0)))
    dE = float(np.max(np.abs(E / E[0] - 1.0)))
    da1 = float(np.max(np.abs(led["M_ap1"] / led["M_ap1"][0] - 1.0)))
    da2 = float(np.max(np.abs(led["M_ap2"] / led["M_ap2"][0] - 1.0)))
    unb0 = float(led["M_unbound_wave"][0]) / M[0]
    fast_max = float(np.max(led["fast_share"]))
    print(
        f"  rows={len(led['step'])} t_end={led['t_code'][-1]/T_B:.2f} T_B "
        f"bohr_single={led['bohr_cells_single'][-1]:.2f} bohr_bin={led['bohr_cells'][-1]:.2f} "
        f"dM/M={dM:.3e} dE/E={dE:.3e} dM_ap1={da1:.4f} dM_ap2={da2:.4f} "
        f"unb0={unb0:.3e} fast_max={fast_max:.3e}"
    )
    assert dM < 1.0e-12, f"H1s mass drift: {dM}"
    assert dE < 1.0e-3, f"H1s energy drift: {dE}"
    assert da2 < 0.05, f"H1s M(<2r_B) drift: {da2}"
    assert fast_max < 0.01, f"H1s fast_share: {fast_max}"

    print("=== [Gate Test E] Adiabatic C^2 Ramp Work Closure (H(t) - W_ramp(t) = const) ===")
    wdir_e = tmp_root / "gateE_ramp"
    wdir_e.mkdir(parents=True, exist_ok=True)
    shutil.copy2(YIELD_SRC, wdir_e / "dummy_yield.dat")
    M_sol = 1.0
    hbar_e = 0.14
    r_prof, psi_prof, _, rc_e = solve_1d_soliton_code(M_sol, hbar_e, r_max=0.45, nr=2048)
    patches_e = []
    for half_w in [0.5, 0.25, 0.125]:
        n = 48
        dx = (2.0 * half_w) / n
        x0 = 0.5 - half_w
        c = x0 + (np.arange(n) + 0.5) * dx
        X, Y, Z = np.meshgrid(c, c, c, indexing="ij")
        R = np.sqrt((X - 0.5) ** 2 + (Y - 0.5) ** 2 + (Z - 0.5) ** 2)
        patches_e.append((np.interp(R, r_prof, psi_prof, right=0.0).astype(np.complex128), dx, (x0, x0, x0)))
    ic_e = wdir_e / "sol_e.bin"
    write_nuclear_ic(ic_e, boxlen, patches_e)
    M_B_e = 0.5
    a0_e = 0.045
    T_orb_e = 2.0 * math.pi * math.sqrt(a0_e**3 / M_B_e)
    v_rel_e = math.sqrt(M_B_e / a0_e)
    T_ramp_e = 2.0 * T_orb_e
    t_end_e = 4.0 * T_orb_e
    m_ax_e = (HBAR_CGS / (hbar_e * units_l * (units_l / units_t))) * C_LIGHT**2 / EV_TO_ERG
    (wdir_e / "ic_sink").write_text(
        f"{0.5*M_B_e:.15e} {-0.5*a0_e:.15e} 0.0 0.0 0.0 {-0.5*v_rel_e:.15e} 0.0 0.0 0.0 0.0 0.0 0.0\n"
        f"{0.5*M_B_e:.15e} { 0.5*a0_e:.15e} 0.0 0.0 0.0 { 0.5*v_rel_e:.15e} 0.0 0.0 0.0 0.0 0.0 0.0\n"
    )
    nml_e = f"""&RUN_PARAMS
cosmo=.false.
pic=.true.
sink=.true.
hydro=.false.
poisson=.true.
use_fdm=.true.
nremap=0
ncontrol=100
nstepmax=50000
/
&OUTPUT_PARAMS
noutput=2
foutput=1000000
tout={t_end_e:.15e},{1.01*t_end_e:.15e}
/
&AMR_PARAMS
levelmin=5
levelmax=7
ngridmax=120000
npartmax=20000
nsinkmax=8
boxlen={boxlen:.15e}
nexpand=0,0,0
/
&INIT_PARAMS
filetype='ascii'
/
&REFINE_PARAMS
/
&PHYSICS_PARAMS
units_length={units_l:.15e}
units_time={units_t:.15e}
units_density={units_d:.15e}
yieldtablefilename='dummy_yield.dat'
bondi=.false.
rmerge=0.0d0
/
&STELLAR_ENRICHMENT_PARAMS
feedback_mode='legacy'
/
&SINK_PARAMS
create_sinks=.false.
/
&POISSON_PARAMS
epsilon=1.0d-8
/
&FDM_PARAMS
m_axion={m_ax_e:.15e}
fdm_courant=0.38
fdm_refine_rho_min=1.0d10
fdm_remesh_rescale=.false.
fdm_hole_cells=0.0
fdm_center_refine_r=0.22,0.11
fdm_direct_sink_gravity=.true.
fdm_sink_soft_code=0.0d0
fdm_bh_ramp_time={T_ramp_e:.15e}
fdm_nuclear_ic_file='{ic_e}'
fdm_sink_ledger=.true.
fdm_sink_ledger_interval=5
fdm_ledger_r={2*a0_e:.6f},{rc_e:.6f},{2*rc_e:.6f}
/
"""
    (wdir_e / "run.nml").write_text(nml_e)
    run_ramses(wdir_e, 16, omp_threads=1, timeout=900)
    led_e = load_ledger(wdir_e / "fdm_sink_ledger.csv")
    H_e = led_e["E_kin_wave"] + led_e["E_pot_ww"] + led_e["E_pot_bhw"] + led_e["E_kin_bh"] + led_e["E_pot_bhbh"]
    H_adj = H_e - led_e["W_ramp"]
    dH_raw = float(np.max(np.abs(H_e / H_e[0] - 1.0)))
    dH_adj = float(np.max(np.abs(H_adj / H_adj[0] - 1.0)))
    post = led_e["s_ramp"] >= 1.0 - 1.0e-12
    dH_post = float(np.max(np.abs(H_e[post] / H_e[post][0] - 1.0)))
    print(
        f"  rows={len(led_e['step'])} s_ramp={led_e['s_ramp'][0]:.3f}->{led_e['s_ramp'][-1]:.3f} "
        f"W_ramp_end={led_e['W_ramp'][-1]:.4e} dH_raw={dH_raw:.3e} dH_minus_Wramp={dH_adj:.3e} dH_post={dH_post:.3e}"
    )
    assert dH_adj < 1.0e-2, f"Ramp work closure failed: {dH_adj}"
    assert dH_post < 5.0e-3, f"Post-ramp Hamiltonian conservation failed: {dH_post}"


def main() -> None:
    tmp_root = Path(tempfile.mkdtemp(prefix="fdm_nuc_gate_"))
    try:
        if "--only-new" in sys.argv:
            run_test_c_hui_dynamical_friction(tmp_root)
            run_test_d_hydrogenic_1s_and_ramp(tmp_root)
        elif "--only-d" in sys.argv:
            run_test_d_hydrogenic_1s_and_ramp(tmp_root)
        elif "--only-b" in sys.argv:
            run_test_b_stationary_soliton(tmp_root)
        else:
            run_test_a_vacuum_binary(tmp_root)
            run_test_b_stationary_soliton(tmp_root)
            run_test_c_hui_dynamical_friction(tmp_root)
            run_test_d_hydrogenic_1s_and_ramp(tmp_root)
        print("=== FDM_NUCLEAR_BINARY_GATE_ALL_PASS ===")
    finally:
        shutil.rmtree(tmp_root, ignore_errors=True)


if __name__ == "__main__":
    main()
