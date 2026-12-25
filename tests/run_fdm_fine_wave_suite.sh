#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"
BIN_DIR="${REPO_ROOT}/bin"
RAMSES="${BIN_DIR}/ramses_final3d"
EXACT="${BIN_DIR}/test_fdm_fine_wave_exact"
PYBIN="/home/kjhan/miniconda3/bin/python3"

if ! command -v mpirun >/dev/null 2>&1; then
  set +euo pipefail
  # shellcheck disable=SC1091
  source /opt/ohpc/pub/intel/oneapi/2025.3/oneapi-vars.sh >/dev/null 2>&1
  set -euo pipefail
fi
export LD_LIBRARY_PATH="/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}"
export PYTHONDONTWRITEBYTECODE=1

if [[ ! -x "${RAMSES}" ]]; then
  echo "ERROR: missing executable ${RAMSES}" >&2
  exit 1
fi
if [[ ! -x "${EXACT}" ]]; then
  echo "ERROR: missing executable ${EXACT}" >&2
  exit 1
fi

WORKDIR="$(mktemp -d /tmp/fdm_fine_wave_suite_XXXXXX)"
trap 'rm -rf "${WORKDIR}"' EXIT

echo "=== FDM Fine-Wave Integration Suite (workdir=${WORKDIR}) ==="

# ------------------------------------------------------------------
# Test 1: Exact algebraic / 4th-order convergence / MPI parity test
# ------------------------------------------------------------------
echo "--- [Test 1] test_fdm_fine_wave_exact (np=1 and np=4) ---"
OMP_NUM_THREADS=2 mpirun -np 1 "${EXACT}" > "${WORKDIR}/exact_np1.log" 2>&1
cat "${WORKDIR}/exact_np1.log"
grep -q "FDM_FINE_WAVE_EXACT_PASS" "${WORKDIR}/exact_np1.log"

OMP_NUM_THREADS=2 mpirun -np 4 "${EXACT}" > "${WORKDIR}/exact_np4.log" 2>&1
cat "${WORKDIR}/exact_np4.log"
grep -q "FDM_FINE_WAVE_EXACT_PASS" "${WORKDIR}/exact_np4.log"

"${PYBIN}" -B - "${WORKDIR}/exact_np1.log" "${WORKDIR}/exact_np4.log" <<'PY'
import re, sys
def parse_norm(path):
    txt = open(path).read()
    m = re.search(r"Lpsi_norm2=\s*([0-9.Ee+-]+)", txt)
    assert m, f"Lpsi_norm2 not found in {path}"
    return float(m.group(1))
n1 = parse_norm(sys.argv[1])
n4 = parse_norm(sys.argv[2])
rel = abs(n4 / n1 - 1.0)
print(f"TEST1_PARITY: Lpsi_norm2_np1={n1:.14e} Lpsi_norm2_np4={n4:.14e} rel_diff={rel:.3e}")
assert rel < 1.0e-12, f"Lpsi_norm2 parity failed: {rel}"
PY

# ------------------------------------------------------------------
# Test 2: 3-level adaptive dual-soliton AMR + LB + checkpoint restart
# ------------------------------------------------------------------
write_dual_soliton_nml() {
  local out_nml="$1"
  local nrestart="$2"
  local foutput="$3"
  local nstepmax="$4"
  local extra_fdm="$5"
  cat > "${out_nml}" <<EOF
&RUN_PARAMS
cosmo=.false.
pic=.false.
hydro=.false.
poisson=.true.
use_fdm=.true.
nrestart=${nrestart}
nremap=2
ncontrol=1
nstepmax=${nstepmax}
/

&OUTPUT_PARAMS
foutput=${foutput}
tout=100.0
/

&AMR_PARAMS
levelmin=5
levelmax=7
ngridmax=120000
boxlen=1.0
nexpand=1,1,1
/

&INIT_PARAMS
filetype='ascii'
/

&REFINE_PARAMS
/

&PHYSICS_PARAMS
units_length=3.0857d21
units_time=3.15576d14
units_density=1.498d-22
/

&POISSON_PARAMS
epsilon=1.0d-6
/

&FDM_PARAMS
m_axion=2.0d-21
fdm_refine_rho_min=1.0d-2
fdm_outer_ledger=.true.
fdm_dual_soliton_ic=.true.
fdm_dual_soliton_rho0=20.0,20.0
fdm_dual_soliton_rc_box=0.06,0.06
fdm_dual_soliton_center_box(1,1:3)=0.38,0.50,0.50
fdm_dual_soliton_center_box(2,1:3)=0.62,0.50,0.50
fdm_dual_soliton_velocity(1,1:3)=0.24,0.32,0.0
fdm_dual_soliton_velocity(2,1:3)=-0.24,-0.32,0.0
${extra_fdm}
/
EOF
}

echo "--- [Test 2a] Dual-soliton 3-level AMR (np=1, 8 steps, foutput=4) ---"
mkdir -p "${WORKDIR}/ds_np1"
write_dual_soliton_nml "${WORKDIR}/ds_np1/run.nml" 0 4 8 ""
(cd "${WORKDIR}/ds_np1" && OMP_NUM_THREADS=2 mpirun -np 1 "${RAMSES}" run.nml > run.log 2>&1) || { tail -n 80 "${WORKDIR}/ds_np1/run.log"; exit 1; }
grep -q "Run completed" "${WORKDIR}/ds_np1/run.log" || { tail -n 80 "${WORKDIR}/ds_np1/run.log"; exit 1; }
grep -E "FDM_FINE_AUDIT|FDM: M_tot=|fdm_kinetic=2|Level  [567]" "${WORKDIR}/ds_np1/run.log" | head -n 30

echo "--- [Test 2b] Dual-soliton 3-level AMR (np=4, 8 steps, foutput=4) ---"
mkdir -p "${WORKDIR}/ds_np4"
write_dual_soliton_nml "${WORKDIR}/ds_np4/run.nml" 0 4 8 ""
(cd "${WORKDIR}/ds_np4" && OMP_NUM_THREADS=2 mpirun -np 4 "${RAMSES}" run.nml > run.log 2>&1) || { tail -n 80 "${WORKDIR}/ds_np4/run.log"; exit 1; }
grep -q "Run completed" "${WORKDIR}/ds_np4/run.log" || { tail -n 80 "${WORKDIR}/ds_np4/run.log"; exit 1; }
grep -E "FDM_FINE_AUDIT|FDM: M_tot=|fdm_kinetic=2|Level  [567]" "${WORKDIR}/ds_np4/run.log" | head -n 30

echo "--- [Test 2c] Dual-soliton mid-run restart (np=4, nrestart=1 -> step 8) ---"
mkdir -p "${WORKDIR}/ds_rst"
cp -a "${WORKDIR}/ds_np4/output_00001" "${WORKDIR}/ds_rst/"
write_dual_soliton_nml "${WORKDIR}/ds_rst/run.nml" 1 4 8 ""
(cd "${WORKDIR}/ds_rst" && OMP_NUM_THREADS=2 mpirun -np 4 "${RAMSES}" run.nml > run.log 2>&1) || { tail -n 80 "${WORKDIR}/ds_rst/run.log"; exit 1; }
grep -q "Run completed" "${WORKDIR}/ds_rst/run.log" || { tail -n 80 "${WORKDIR}/ds_rst/run.log"; exit 1; }

"${PYBIN}" -B - "${WORKDIR}/ds_np1/run.log" "${WORKDIR}/ds_np4/run.log" "${WORKDIR}/ds_rst/run.log" "${WORKDIR}/ds_np4/output_00002/fdm_outer_wave_provenance_00002.txt" <<'PY'
import re, sys

def parse_fdm(path):
    rows = []
    for line in open(path):
        m = re.search(
            r"FDM:\s+M_tot=\s*([0-9.Ee+-]+)\s+rho_max=\s*([0-9.Ee+-]+).*?top_lv=\s*(\d+)",
            line,
        )
        if m:
            rows.append((float(m.group(1)), float(m.group(2)), int(m.group(3))))
    assert rows, f"No FDM diagnostic lines found in {path}"
    audits = re.findall(
        r"FDM_FINE_AUDIT:\s+top_lv=\s*(\d+)\s+null_defect=\s*([0-9.Ee+-]+)\s+vol_defect=\s*([0-9.Ee+-]+)\s+herm_err=\s*([0-9.Ee+-]+)",
        open(path).read(),
    )
    return rows, audits

r1, a1 = parse_fdm(sys.argv[1])
r4, a4 = parse_fdm(sys.argv[2])
rr, ar = parse_fdm(sys.argv[3])

m1_0, _, top1_0 = r1[0]; m1_e, rho1_e, top1_e = r1[-1]
m4_0, _, top4_0 = r4[0]; m4_e, rho4_e, top4_e = r4[-1]
mr_e, rhor_e, topr_e = rr[-1]

d1 = abs(m1_e / m1_0 - 1.0)
d4 = abs(m4_e / m4_0 - 1.0)
mp_14 = abs(m4_e / m1_e - 1.0)
rp_14 = abs(rho4_e / rho1_e - 1.0)
mp_rst = abs(mr_e / m4_e - 1.0)
rp_rst = abs(rhor_e / rho4_e - 1.0)

print(f"TEST2_NP1: steps={len(r1)} top_lv={top1_0}->{top1_e} M0={m1_0:.12e} Mend={m1_e:.12e} dM/M={d1:.3e} rho_max={rho1_e:.6e}")
print(f"TEST2_NP4: steps={len(r4)} top_lv={top4_0}->{top4_e} M0={m4_0:.12e} Mend={m4_e:.12e} dM/M={d4:.3e} rho_max={rho4_e:.6e}")
print(f"TEST2_RST: steps={len(rr)} top_lv={topr_e} Mend={mr_e:.12e} rho_max={rhor_e:.6e}")
print(f"TEST2_PARITY_1V4: dM={mp_14:.3e} drho={rp_14:.3e}")
print(f"TEST2_PARITY_RST: dM={mp_rst:.3e} drho={rp_rst:.3e}")
if a1:
    print(f"TEST2_AUDIT_NP1: {a1}")
if a4:
    print(f"TEST2_AUDIT_NP4: {a4}")
for label, auds in [("np1", a1), ("np4", a4), ("rst", ar)]:
    for top_s, nd_s, vd_s, he_s in auds:
        assert float(nd_s) < 1.0e-12, f"{label} null_defect {nd_s}"
        assert float(vd_s) < 1.0e-12, f"{label} vol_defect {vd_s}"
        assert float(he_s) < 1.0e-13, f"{label} herm_err {he_s}"

assert top1_0 == 7 and top1_e == 7 and top4_0 == 7 and top4_e == 7 and topr_e == 7, \
    f"Expected sustained 3-level refinement == 7, got {top1_0}->{top1_e}, {top4_0}->{top4_e}, rst={topr_e}"
assert m1_0 > 0.1, f"Unexpected dual-soliton mass {m1_0}"
assert d1 < 1.0e-12, f"np1 mass drift {d1}"
assert d4 < 1.0e-12, f"np4 mass drift {d4}"
assert mp_14 < 1.0e-12, f"1v4 mass parity {mp_14}"
assert rp_14 < 1.0e-10, f"1v4 rho_max parity {rp_14}"
assert mp_rst < 1.0e-10, f"restart mass parity {mp_rst}"
assert rp_rst < 1.0e-10, f"restart rho_max parity {rp_rst}"

prov = open(sys.argv[4]).read()
assert "fdm_kinetic = 2" in prov, "provenance missing fdm_kinetic = 2"
assert "fdm_nrefine_dB = 16" in prov, "provenance missing fdm_nrefine_dB = 16"
print("TEST2_PROVENANCE_OK: fdm_kinetic = 2, fdm_nrefine_dB = 16")
PY

# ------------------------------------------------------------------
# Test 3: Two-SMBH-sink (pic=.true., sink=.true.) + Bohr-radius AMR FDM
# ------------------------------------------------------------------
write_sink_nml() {
  local out_nml="$1"
  cat > "${out_nml}" <<EOF
&RUN_PARAMS
cosmo=.false.
pic=.true.
sink=.true.
hydro=.false.
poisson=.true.
use_fdm=.true.
nremap=2
ncontrol=1
nstepmax=7
/

&OUTPUT_PARAMS
noutput=2
foutput=6
tout=0.0,100.0
/

&AMR_PARAMS
levelmin=5
levelmax=7
ngridmax=120000
npartmax=10000
nsinkmax=100
boxlen=1.0
nexpand=1,1,1
/

&INIT_PARAMS
filetype='ascii'
/

&REFINE_PARAMS
/

&PHYSICS_PARAMS
units_length=3.0857d21
units_time=3.15576d14
units_density=1.498d-22
yieldtablefilename='dummy_yield.dat'
bondi=.false.
/

&STELLAR_ENRICHMENT_PARAMS
feedback_mode='legacy'
/

&SINK_PARAMS
create_sinks=.false.
/

&POISSON_PARAMS
epsilon=1.0d-6
/

&FDM_PARAMS
m_axion=2.0d-21
fdm_refine_rho_min=1.0d10
fdm_hole_cells=4.0
fdm_dual_soliton_ic=.true.
fdm_dual_soliton_rho0=20.0,20.0
fdm_dual_soliton_rc_box=0.06,0.06
fdm_dual_soliton_center_box(1,1:3)=0.42,0.50,0.50
fdm_dual_soliton_center_box(2,1:3)=0.58,0.50,0.50
fdm_dual_soliton_velocity(1,1:3)=0.0,0.20,0.0
fdm_dual_soliton_velocity(2,1:3)=0.0,-0.20,0.0
/
EOF
}

for np in 1 4; do
  echo "--- [Test 3] Two-SMBH-sink + Bohr-radius AMR FDM (np=${np}, 6 steps) ---"
  mkdir -p "${WORKDIR}/sink_np${np}"
  cp "${REPO_ROOT}/simulation/snrt/config/snrt_agn_driver_faithful_smoke_yields.dat" "${WORKDIR}/sink_np${np}/dummy_yield.dat"
  cat > "${WORKDIR}/sink_np${np}/ic_sink" <<'EOF'
0.05 -0.08 0.0 0.0 0.0  0.15 0.0 0.0 0.0 0.0 0.0 0.0
0.05  0.08 0.0 0.0 0.0 -0.15 0.0 0.0 0.0 0.0 0.0 0.0
EOF
  write_sink_nml "${WORKDIR}/sink_np${np}/run.nml"
  (cd "${WORKDIR}/sink_np${np}" && OMP_NUM_THREADS=2 mpirun -np "${np}" "${RAMSES}" run.nml > run.log 2>&1) || { tail -n 80 "${WORKDIR}/sink_np${np}/run.log"; exit 1; }
  grep -q "Run completed" "${WORKDIR}/sink_np${np}/run.log" || { tail -n 80 "${WORKDIR}/sink_np${np}/run.log"; exit 1; }
  grep -E "FDM: M_tot=|FDM WARNING: SMBH Bohr" "${WORKDIR}/sink_np${np}/run.log" | tail -n 4
done

"${PYBIN}" -B - "${WORKDIR}/sink_np1" "${WORKDIR}/sink_np4" <<'PY'
import math, re, sys
from pathlib import Path

def load_fdm(d):
    rows = []
    for line in (Path(d) / "run.log").read_text().splitlines():
        m = re.search(r"FDM:\s+M_tot=\s*([0-9.Ee+-]+)\s+rho_max=\s*([0-9.Ee+-]+).*?top_lv=\s*(\d+)(?:\s+bohr=\s*([0-9.Ee+-]+))?", line)
        if m:
            rows.append((float(m.group(1)), float(m.group(2)), int(m.group(3)), float(m.group(4)) if m.group(4) else 0.0))
    assert rows, f"No FDM diagnostics in {d}"
    return rows

def load_sink_csv(d, out_idx):
    p = Path(d) / f"output_{out_idx:05d}" / f"sink_{out_idx:05d}.csv"
    rows = []
    for ln in p.read_text().splitlines():
        ln = ln.strip()
        if not ln or ln.startswith("#"):
            continue
        vals = [float(x) for x in ln.split(",")]
        assert all(math.isfinite(v) for v in vals), f"Non-finite sink CSV row in {p}: {ln}"
        rows.append(vals)
    assert len(rows) == 2, f"Expected 2 sinks in {p}, got {len(rows)}"
    return rows

def latest_out_idx(d):
    outs = sorted(int(p.name.split("_")[1]) for p in Path(d).glob("output_*") if p.is_dir())
    assert outs, f"No outputs in {d}"
    return outs[-1]

r1 = load_fdm(sys.argv[1])
r4 = load_fdm(sys.argv[2])
dm1 = abs(r1[-1][0] / r1[0][0] - 1.0)
dm4 = abs(r4[-1][0] / r4[0][0] - 1.0)
mp_14 = abs(r4[-1][0] / r1[-1][0] - 1.0)
assert r1[-1][2] == 7 and r4[-1][2] == 7, f"Expected around_holes top_lv=7, got np1={r1[-1][2]} np4={r4[-1][2]}"
assert dm1 < 1.0e-12 and dm4 < 1.0e-12, f"Mass drift np1={dm1} np4={dm4}"
assert mp_14 < 1.0e-11, f"M_tot parity 1v4={mp_14}"

idx1, idx4 = latest_out_idx(sys.argv[1]), latest_out_idx(sys.argv[2])
assert idx1 == idx4 and idx1 >= 2, f"Expected matching >=2 outputs, got {idx1} vs {idx4}"
s1_0, s1_e = load_sink_csv(sys.argv[1], 1), load_sink_csv(sys.argv[1], idx1)
s4_e = load_sink_csv(sys.argv[2], idx4)
dvx = max(abs(s1_e[k][5] - s1_0[k][5]) for k in range(2))
dx_14 = max(abs(s1_e[k][c] - s4_e[k][c]) for k in range(2) for c in (2, 3, 4))
dv_14 = max(abs(s1_e[k][c] - s4_e[k][c]) for k in range(2) for c in (5, 6, 7))
print(f"TEST3_SINK_OK: top_lv={r1[-1][2]} bohr={r1[-1][3]:.4f} dM1={dm1:.3e} dM4={dm4:.3e} M_1v4={mp_14:.3e} dvx={dvx:.3e} dx_1v4={dx_14:.3e} dv_1v4={dv_14:.3e}")
assert dvx > 1.0e-6, f"Expected nonzero SMBH kick dvx, got {dvx}"
# sink_XXXXX.csv formats floats as ES21.10 (~1e-11 rounding) and RAMSES sink-sink Poisson uses epsilon=1e-6
assert dx_14 < 1.0e-9 and dv_14 < 1.0e-8, f"SMBH 1v4 parity failed: dx={dx_14} dv={dv_14}"
PY

# ------------------------------------------------------------------
# Test 4: Legacy fdm_kinetic=1 regression + Python provenance pytest
# ------------------------------------------------------------------
echo "--- [Test 4a] Legacy fdm_kinetic=1 (np=2, 4 steps) ---"
mkdir -p "${WORKDIR}/legacy_np2"
write_dual_soliton_nml "${WORKDIR}/legacy_np2/run.nml" 0 100 4 "fdm_kinetic=1"
(cd "${WORKDIR}/legacy_np2" && OMP_NUM_THREADS=2 mpirun -np 2 "${RAMSES}" run.nml > run.log 2>&1) || { tail -n 80 "${WORKDIR}/legacy_np2/run.log"; exit 1; }
grep -q "Run completed" "${WORKDIR}/legacy_np2/run.log" || { tail -n 80 "${WORKDIR}/legacy_np2/run.log"; exit 1; }
grep "FDM: M_tot=" "${WORKDIR}/legacy_np2/run.log" | tail -n 2

echo "--- [Test 4b] Python provenance pytest ---"
(cd "${REPO_ROOT}" && "${PYBIN}" -B -m pytest -p no:cacheprovider -q \
  patch/lagRamses/aux/test_output_fdm_outer_wave_provenance_source.py \
  patch/lagRamses/aux/test_validate_dm_run_provenance.py)

# ------------------------------------------------------------------
# Test 5: Multi-level Grafic2 Zoom IC + Coarse Fluid + Restart + Speed Gate
# ------------------------------------------------------------------
echo "--- [Test 5] Generating Grafic2 zoom & uniform Zel'dovich ICs ---"
"${PYBIN}" -B - "${WORKDIR}" <<'PY'
import math, struct, sys
from pathlib import Path
import numpy as np

root = Path(sys.argv[1])
a_start, h0, L_mpch, om, ol, ob = 0.02, 70.0, 0.7, 1.0, 0.0, 0.0
h = h0 / 100.0
L_mpc = L_mpch / h
rate = 100.0 * L_mpch / math.sqrt(a_start)
waves = [((1, 0, 0), 0.08, 0.4), ((0, 2, 1), 0.06, 1.0), ((3, 1, -2), 0.04, 2.2)]

def rec(b):
    return struct.pack("<i", len(b)) + b + struct.pack("<i", len(b))

def shift(q):
    s = np.zeros(q.shape)
    for k, amp, ph in waves:
        k = np.array(k, float)
        s -= (amp / (2.0 * math.pi * (k @ k)) * np.sin(2.0 * math.pi * (q @ k) + ph))[..., None] * k
    return s

def write_ic(name, levels, keep):
    d = root / name
    for lev, first, n in levels:
        at = d / f"level_{lev:03d}"
        at.mkdir(parents=True, exist_ok=True)
        dx = L_mpc / (2 ** lev)
        i = (first + np.arange(n) + 0.5) / (2 ** lev)
        q = np.stack(np.meshgrid(i, i, i, indexing="ij")[::-1], -1)
        s = shift(q)
        j = np.arange(n)
        lo, hi = keep if keep and lev == levels[-1][0] else (0, n)
        in_ = (j >= lo) & (j < hi)
        head = rec(struct.pack("<3i9f", n, n, n, dx, first * dx, first * dx, first * dx, a_start, om, ol, h0, ob))
        data = {f"ic_posc{c}": s[..., k] * L_mpch for k, c in enumerate("xyz")}
        data.update({f"ic_velc{c}": s[..., k] * rate for k, c in enumerate("xyz")})
        data["ic_refmap"] = (in_[:, None, None] & in_[None, :, None] & in_[None, None, :]) * 1.0
        for fname, arr in data.items():
            (at / fname).write_bytes(head + b"".join(rec(p.tobytes()) for p in np.asarray(arr, dtype="<f4")))

write_ic("ic_zoom", [(5, 0, 32), (6, 16, 32)], (8, 24))
write_ic("ic_uniform", [(6, 0, 64)], None)
print("TEST5_IC_OK")
PY

write_zoom_nml() {
  local out_nml="$1"
  local ic_mode="$2"
  local m_axion="$3"
  local fl_lv="$4"
  local nrestart="$5"
  local init_block=""
  local lmin=5
  if [[ "${ic_mode}" == "uniform" ]]; then
    lmin=6
    init_block="initfile(1)='${WORKDIR}/ic_uniform/level_006'"
  else
    lmin=5
    init_block="initfile(1)='${WORKDIR}/ic_zoom/level_005'
initfile(2)='${WORKDIR}/ic_zoom/level_006'"
  fi
  cat > "${out_nml}" <<EOF
&RUN_PARAMS
cosmo=.true.
pic=.false.
hydro=.false.
poisson=.true.
use_fdm=.true.
nrestart=${nrestart}
nremap=4
ncontrol=1
nstepmax=10000
/

&OUTPUT_PARAMS
noutput=4
aout=0.02,0.035,0.05,0.0501
/

&AMR_PARAMS
levelmin=${lmin}
levelmax=6
ngridmax=120000
boxlen=1.0
nexpand=1,1
/

&INIT_PARAMS
filetype='grafic'
${init_block}
/

&REFINE_PARAMS
/

&POISSON_PARAMS
epsilon=1.0d-6
/

&FDM_PARAMS
m_axion=${m_axion}
fdm_refine_rho_min=0.0
fdm_fluid_levels=${fl_lv}
fdm_match_aout=.true.
fdm_outer_ledger=.true.
/
EOF
}

for cfg in "zoom_uniform:uniform:0.15d-22:0:4" \
           "zoom_wave_np1:zoom:0.15d-22:0:1" \
           "zoom_wave_np4:zoom:0.15d-22:0:4" \
           "zoom_fluid_np4:zoom:0.15d-22:1:4"; do
  IFS=":" read -r name ic_mode m_ax fl_lv np <<< "${cfg}"
  echo "--- [Test 5] ${name} (np=${np}, fluid=${fl_lv}) ---"
  mkdir -p "${WORKDIR}/${name}"
  write_zoom_nml "${WORKDIR}/${name}/run.nml" "${ic_mode}" "${m_ax}" "${fl_lv}" 0
  (cd "${WORKDIR}/${name}" && OMP_NUM_THREADS=2 mpirun -np "${np}" "${RAMSES}" run.nml > run.log 2>&1) || { tail -n 80 "${WORKDIR}/${name}/run.log"; exit 1; }
  grep -q "Run completed" "${WORKDIR}/${name}/run.log" || { tail -n 80 "${WORKDIR}/${name}/run.log"; exit 1; }
  grep "FDM: M_tot=" "${WORKDIR}/${name}/run.log" | tail -n 2
done

for cfg in "zoom_wave_rst:zoom_wave_np4:0" "zoom_fluid_rst:zoom_fluid_np4:1"; do
  IFS=":" read -r name src fl_lv <<< "${cfg}"
  echo "--- [Test 5] ${name} (np=4, nrestart=2, fluid=${fl_lv}) ---"
  mkdir -p "${WORKDIR}/${name}"
  cp -a "${WORKDIR}/${src}/output_00002" "${WORKDIR}/${name}/"
  write_zoom_nml "${WORKDIR}/${name}/run.nml" "zoom" "0.15d-22" "${fl_lv}" 2
  (cd "${WORKDIR}/${name}" && OMP_NUM_THREADS=2 mpirun -np 4 "${RAMSES}" run.nml > run.log 2>&1) || { tail -n 80 "${WORKDIR}/${name}/run.log"; exit 1; }
  grep -q "Run completed" "${WORKDIR}/${name}/run.log" || { tail -n 80 "${WORKDIR}/${name}/run.log"; exit 1; }
done

echo "--- [Test 5] zoom_too_fast (expect fail-closed speed gate) ---"
mkdir -p "${WORKDIR}/zoom_too_fast"
write_zoom_nml "${WORKDIR}/zoom_too_fast/run.nml" "zoom" "20.0d-22" 0 0
set +e
(cd "${WORKDIR}/zoom_too_fast" && OMP_NUM_THREADS=2 mpirun -np 2 "${RAMSES}" run.nml > run.log 2>&1)
rc_fast=$?
set -e
if grep -q "Run completed" "${WORKDIR}/zoom_too_fast/run.log"; then
  echo "ERROR: zoom_too_fast unexpectedly completed!" >&2
  tail -n 40 "${WORKDIR}/zoom_too_fast/run.log" >&2
  exit 1
fi
grep -qE "ERROR: zoom IC velocity exceeds|fdm_fluid_levels" "${WORKDIR}/zoom_too_fast/run.log" || {
  echo "ERROR: zoom_too_fast missing speed-gate diagnostic!" >&2
  tail -n 40 "${WORKDIR}/zoom_too_fast/run.log" >&2
  exit 1
}
grep -E "velocity exceeds|fdm_fluid_levels" "${WORKDIR}/zoom_too_fast/run.log" | head -n 5

"${PYBIN}" -B - "${WORKDIR}" <<'PY'
import math, re, struct, sys
from pathlib import Path
import numpy as np

root = Path(sys.argv[1])
waves = [((1, 0, 0), 0.08, 0.4), ((0, 2, 1), 0.06, 1.0), ((3, 1, -2), 0.04, 2.2)]

def shift(q):
    s = np.zeros(q.shape)
    for k, amp, ph in waves:
        k = np.array(k, float)
        s -= (amp / (2.0 * math.pi * (k @ k)) * np.sin(2.0 * math.pi * (q @ k) + ph))[..., None] * k
    return s

def matter(x):
    q = x - shift(x)
    for _ in range(60):
        q = x - shift(q)
    J = np.broadcast_to(np.eye(3), q.shape + (3,)).copy()
    for k, amp, ph in waves:
        k = np.array(k, float)
        J -= (amp / (k @ k) * np.cos(2.0 * math.pi * (q @ k) + ph))[..., None, None] * np.outer(k, k)
    return 1.0 / np.linalg.det(J)

def read_rec(fp):
    hdr = fp.read(4)
    if not hdr:
        return None
    n = struct.unpack("<i", hdr)[0]
    data = fp.read(n)
    n2 = struct.unpack("<i", fp.read(4))[0]
    assert n == n2, f"Fortran marker mismatch {n} != {n2}"
    return data

def skip_rec(fp):
    n = struct.unpack("<i", fp.read(4))[0]
    fp.seek(n, 1)
    n2 = struct.unpack("<i", fp.read(4))[0]
    assert n == n2

def read_ramses_fdm(outdir, fluid_levels=0):
    outdir = Path(outdir)
    amr_files = sorted(outdir.glob("amr_*.out*"))
    assert amr_files, f"No amr files in {outdir}"
    idx_str = outdir.name.split("_")[1]
    levs, xs, rhos, phases = [], [], [], []
    for af in amr_files:
        cpuid = int(af.name.split(".out")[1])
        ff = outdir / f"fdm_{idx_str}.out{cpuid:05d}"
        with open(af, "rb") as fa, open(ff, "rb") as fd:
            ncpu = struct.unpack("<i", read_rec(fa))[0]
            ndim = struct.unpack("<i", read_rec(fa))[0]
            skip_rec(fa)  # nx,ny,nz
            nlevelmax = struct.unpack("<i", read_rec(fa))[0]
            skip_rec(fa)  # ngridmax
            nboundary = struct.unpack("<i", read_rec(fa))[0]
            for _ in range(13):  # ngrid_current..mass_sph
                skip_rec(fa)
            for _ in range(4):   # headl,taill,numbl,numbtot
                skip_rec(fa)
            if nboundary > 0:
                for _ in range(3):
                    skip_rec(fa)
            skip_rec(fa)  # headf..
            ordering = read_rec(fa).decode("ascii", errors="ignore").strip()
            if ordering == "bisection":
                for _ in range(5): skip_rec(fa)
            elif ordering == "ksection":
                for _ in range(10): skip_rec(fa)
            else:
                skip_rec(fa)
            for _ in range(3):  # son, flag1, cpu_map coarse
                skip_rec(fa)

            ncpu_f = struct.unpack("<i", read_rec(fd))[0]
            ndim_f = struct.unpack("<i", read_rec(fd))[0]
            nlev_f = struct.unpack("<i", read_rec(fd))[0]
            nbnd_f = struct.unpack("<i", read_rec(fd))[0]
            assert (ncpu_f, ndim_f, nlev_f, nbnd_f) == (ncpu, ndim, nlevelmax, nboundary)

            for il in range(1, nlevelmax + 1):
                dx = 0.5 ** il
                for ib in range(1, nboundary + ncpu + 1):
                    il_f = struct.unpack("<i", read_rec(fd))[0]
                    ncache = struct.unpack("<i", read_rec(fd))[0]
                    assert il_f == il
                    if ncache == 0:
                        continue
                    # AMR: ind_grid, next, prev, xg(3), father, nbor(6), son(8), cpu_map(8), flag1(8)
                    for _ in range(3): skip_rec(fa)
                    xg = np.stack([np.frombuffer(read_rec(fa), "<f8") for _ in range(3)], -1)
                    for _ in range(7): skip_rec(fa)
                    sons = np.stack([np.frombuffer(read_rec(fa), "<i4") for _ in range(8)], -1)
                    for _ in range(16): skip_rec(fa)

                    re_c = np.empty((ncache, 8), dtype=np.float64)
                    im_c = np.empty((ncache, 8), dtype=np.float64)
                    for ind in range(8):
                        re_c[:, ind] = np.frombuffer(read_rec(fd), "<f8")
                        im_c[:, ind] = np.frombuffer(read_rec(fd), "<f8")
                    if ib != cpuid:
                        continue
                    for ind in range(8):
                        m = sons[:, ind] == 0
                        if not np.any(m):
                            continue
                        off = np.array([(ind & 1) - 0.5, ((ind >> 1) & 1) - 0.5, ((ind >> 2) & 1) - 0.5]) * dx
                        x = xg[m] + off
                        levs.append(np.full(x.shape[0], il, dtype=int))
                        xs.append(x)
                        if il < 5 + fluid_levels:
                            rhos.append(re_c[m, ind])
                            phases.append(im_c[m, ind])
                        else:
                            rhos.append(re_c[m, ind] ** 2 + im_c[m, ind] ** 2)
                            phases.append(np.arctan2(im_c[m, ind], re_c[m, ind]))
    lev = np.concatenate(levs); x = np.concatenate(xs); rho = np.concatenate(rhos); ph = np.concatenate(phases)
    order = np.lexsort((x[:, 0], x[:, 1], x[:, 2], lev))
    return {"lev": lev[order], "x": x[order], "rho": rho[order], "phase": ph[order]}

def mass_drift(d):
    vals = [float(m.group(1)) for ln in (Path(d) / "run.log").read_text().splitlines()
            for m in [re.search(r"FDM:\s+M_tot=\s*([0-9.Ee+-]+)", ln)] if m]
    assert vals, f"No FDM mass in {d}"
    return abs(vals[-1] / vals[0] - 1.0)

rms = lambda a: float(np.sqrt((a ** 2).mean()))

# Check sidecar state persisted with fdm_fluid_levels=1
sf = root / "zoom_fluid_np4" / "output_00002" / "fdm_fine_state_00002.dat"
assert sf.exists(), f"Missing sidecar {sf}"
stxt = sf.read_text().splitlines()
assert stxt[0].strip() == "FDM_FINE_STATE_V1", f"Bad sidecar header: {stxt[0]}"

# Check initial Zel'dovich density at a=0.02
q0 = read_ramses_fdm(root / "zoom_wave_np4" / "output_00001", 0)
start_err = [rms(q0["rho"][q0["lev"] == lv] / matter(q0["x"][q0["lev"] == lv]) - 1.0) for lv in (5, 6)]

# Uniform reference at a=0.05
qu = read_ramses_fdm(root / "zoom_uniform" / "output_00003", 0)
uni = np.zeros((64, 64, 64))
uni[tuple(np.floor(64.0 * qu["x"]).astype(int).T)] = qu["rho"]
crs = uni.reshape(32, 2, 32, 2, 32, 2).mean((1, 3, 5))

qw1 = read_ramses_fdm(root / "zoom_wave_np1" / "output_00003", 0)
qw4 = read_ramses_fdm(root / "zoom_wave_np4" / "output_00003", 0)
qwr = read_ramses_fdm(root / "zoom_wave_rst" / "output_00003", 0)
qf4 = read_ramses_fdm(root / "zoom_fluid_np4" / "output_00003", 1)
qfr = read_ramses_fdm(root / "zoom_fluid_rst" / "output_00003", 1)

wave_err = [rms(qw4["rho"][qw4["lev"] == lv] / m[tuple(np.floor(n * qw4["x"][qw4["lev"] == lv]).astype(int).T)] - 1.0)
            for lv, n, m in ((5, 32, crs), (6, 64, uni))]
fluid_err = [rms(qf4["rho"][qf4["lev"] == lv] / m[tuple(np.floor(n * qf4["x"][qf4["lev"] == lv]).astype(int).T)] - 1.0)
             for lv, n, m in ((5, 32, crs), (6, 64, uni))]

p_w_14 = max(float(np.abs(qw4[k] - qw1[k]).max()) for k in ("rho", "phase"))
p_w_rst = max(float(np.abs(qwr[k] - qw4[k]).max()) for k in ("rho", "phase"))
p_f_rst = max(float(np.abs(qfr[k] - qf4[k]).max()) for k in ("rho", "phase"))
md = max(mass_drift(root / n) for n in ("zoom_uniform", "zoom_wave_np1", "zoom_wave_np4", "zoom_fluid_np4"))

print(f"TEST5_ZOOM_OK: start_err={start_err} wave_err={wave_err} fluid_err={fluid_err} dM_max={md:.3e} wave_1v4={p_w_14:.3e} wave_rst={p_w_rst:.3e} fluid_rst={p_f_rst:.3e}")
assert max(start_err) < 5.0e-4, f"start_err={start_err}"
assert max(wave_err + fluid_err) < 3.0e-3, f"zoom errors wave={wave_err} fluid={fluid_err}"
assert md < 1.0e-12, f"mass drift {md}"
assert p_w_14 < 1.0e-11, f"wave 1v4 parity {p_w_14}"
assert p_w_rst < 1.0e-12, f"wave restart parity {p_w_rst}"
assert p_f_rst < 1.0e-12, f"fluid restart parity {p_f_rst}"
PY

echo "=== FDM_FINE_WAVE_SUITE_ALL_PASS ==="
