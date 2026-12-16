#!/bin/bash
#SBATCH --job-name=rar-fdm-amr-clock
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:25:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/fdm_amr_clock_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/fdm_amr_clock_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?Pass the diagnostic source revision}
[[ "${2:-2}" == 1 || "${2:-2}" == 2 ]]
substeps=${2:-2}
clock_mode=${4:-measure}
case "$clock_mode" in
    measure) ;;
    verify|verify-fine|verify-flux) test "$substeps" -eq 1 ;;
    verify-subcycle|verify-subcycle-mpi|verify-subcycle-unequal|verify-subcycle-mpi-unequal) test "$substeps" -eq 2 ;;
    *) exit 2 ;;
esac
ranks=${SLURM_NTASKS:-1}
remote_credits=0
unequal_steps=0
if [[ "$clock_mode" == verify-subcycle-mpi* ]]; then
    test "$ranks" -gt 1
    remote_credits=1
fi
if [[ "$clock_mode" == verify-subcycle*-unequal ]]; then unequal_steps=1; fi
kinetic=1
courant=0.5
wave_courant=-1.0
x_refine=0.5
y_refine=0.4375
z_refine=0.5
cn_tol=1.0d-10
hybrid=.false.
cases=(all_wave hjm_wave)
if [[ "$clock_mode" == verify-fine ]]; then
    # At hbar_code=2.059e-7, the Nyquist caps are about 0.138 and
    # 0.035 at L6 and L7. The expansion cap is about 0.056.
    # HJM forces CN on the wave levels, so use the all-wave control.
    kinetic=0
    courant=0.0007
    cases=(all_wave)
elif [[ "$clock_mode" == verify-flux || "$clock_mode" == verify-subcycle* ]]; then
    cases=(hjm_wave)
    if [[ "$clock_mode" == verify-subcycle* ]]; then cn_tol=1.0d-13; fi
fi
if (( unequal_steps )); then
    # Let the wave's measured phase gradient constrain the fine CFL.
    # Tripling the synthetic FDM seed velocities strengthens that constraint.
    hybrid=.true.
    wave_courant=0.000002
fi
if (( remote_credits )); then
    # Put three fine-patch faces on the two-rank Hilbert midplanes.
    x_refine=0.375
    y_refine=0.375
    z_refine=0.375
fi
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/fdm_amr_clock_reproduction.sbatch")
source_run=$base/runs/fdm_spatial_convergence_1765652
build=$base/runs/fdm_grafic_phase_1764758
manifest=executable.sha256
if [[ -n "${3:-}" ]]; then
    [[ "$3" =~ ^[1-9][0-9]*$ ]]
    build=$base/builds/bimond_rational_$3
    manifest=payload.sha256
    grep -Fxq BUILD_COMPLETE "$build/COMPLETE"
    binary_rev=$(awk '$1=="commit" {print $2; exit}' "$build/revision.txt")
    [[ "$binary_rev" =~ ^[a-f0-9]{40}$ ]]
    git -C "$repo" diff --quiet "$binary_rev" "$rev" -- . ':(exclude)provenance' ':(exclude)tests'
fi
(cd "$build" && sha256sum --strict --status -c "$manifest")
(cd "$source_run" && grep -Fxq FDM_NONLINEAR_FORCE_VERIFIED COMPLETE
 sha256sum --strict --status -c inputs.sha256)
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 2147483648
root=$base/runs/fdm_amr_clock_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
printf 'binary=%s\n' "$build/ramses_final3d" > binary_origin.txt
sha256sum "$build/ramses_final3d" > executable.sha256
git -C "$repo" show "$rev:tests/check_fdm_clock.py" > check_fdm_clock.py
git -C "$repo" show "$rev:tests/check_fdm_interface_flux.py" > check_fdm_interface_flux.py
cat > output_policy.txt <<POLICY
Effective inputs under $root for ${cases[*]}.
Short fixed-patch L6 to L7 hydro and FDM clock reproduction, with $substeps child steps per coarse step. Clock mode: $clock_mode, ranks=$ranks, fdm_kinetic=$kinetic, fdm_courant=$courant, fdm_wave_courant=$wave_courant, fdm_cn_tol=$cn_tol, fdm_hybrid=$hybrid.
noutput=1, unreachable aout=1.1 and tout=1.0d100. Periodic snapshot and backup intervals 1000000000.
No simulation dumps or backups. Source and diagnostic data budget 2 GiB. Free bytes at launch $free.
POLICY
mkdir ic ic_fine
cp "$source_run"/positive_64/ic/ic_* ic/
cp "$source_run"/positive_128/ic/ic_* ic_fine/
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
for name in ${!RAR_@}; do unset "$name"; done
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1 RAR_FDM_CLOCK=1
if [[ "$clock_mode" == verify-flux || "$clock_mode" == verify-subcycle* ]]; then export RAR_FDM_FLUX_AUDIT=1; fi
if [[ "$clock_mode" == verify-subcycle* ]]; then export RAR_FDM_HJM_SUBCYCLE=1; fi
py=(env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB)
"${py[@]}" - "$remote_credits" "$unequal_steps" <<'PY'
from pathlib import Path
import struct
import sys

# Retain the base IC header and write a central binary patch in native GRAFIC order.
ic = Path("ic")
with (ic / "ic_deltab").open("rb") as stream:
    header = stream.read(56)
assert len(header) == 56 and struct.unpack_from("<4i", header) == (48, 64, 64, 64)
length = struct.pack("<i", 64**2 * 4)
empty = bytes(64**2 * 4)
slab = bytearray(empty)
x0, y0, z0 = (16, 16, 16) if sys.argv[1] == "1" else (24, 20, 24)
for y in range(y0, y0 + 16):
    for x in range(x0, x0 + 16):
        struct.pack_into("<f", slab, 4*(64*y+x), 1.)
with (ic / "ic_refmap").open("xb") as stream:
    stream.write(header)
    for z in range(64):
        stream.write(length + (bytes(slab) if z0 <= z < z0 + 16 else empty) + length)

# The fine directory declares the additional initial level and terminates
# the registered mask. Both IC grids use the same physical modes.
fine = Path("ic_fine")
with (fine / "ic_deltab").open("rb") as stream:
    header = stream.read(56)
assert len(header) == 56 and struct.unpack_from("<4i", header) == (48, 128, 128, 128)
length = struct.pack("<i", 128**2 * 4)
plane = length + bytes(128**2 * 4) + length
with (fine / "ic_refmap").open("xb") as stream:
    stream.write(header)
    for z in range(128):
        stream.write(plane)

if sys.argv[2] == "1":
    import numpy as np
    from scipy.io import FortranFile

    for folder, n in ((ic, 64), (fine, 128)):
        for axis in "xyz":
            path = folder / f"ic_velc{axis}"
            temporary = path.with_suffix(".scaled")
            with FortranFile(path, "r") as source, FortranFile(temporary, "w") as output:
                output.write_record(source.read_record(np.uint8))
                for z in range(n):
                    values = source.read_reals("<f4")
                    if len(values) != n*n or not np.isfinite(values).all():
                        raise ValueError("Invalid GRAFIC FDM velocity plane")
                    output.write_record((3.0*values).astype("<f4"))
            temporary.replace(path)
PY
for name in "${cases[@]}"; do
    mkdir "$name"
    hjm=.false.
    if [[ "$name" == hjm_wave ]]; then hjm=.true.; fi
    sed -e 's/^ nstepmax=256$/ nstepmax=4/' \
        -e "s/^ nsubcycle=1$/ nsubcycle=$substeps,1/" \
        -e 's/^ noutput=2$/ noutput=1/' \
        -e 's/^ aout=.*$/ aout=1.1/' -e 's/^ tout=.*$/ tout=1.0d100/' \
        -e "s|^ initfile(1)='ic'$| initfile(1)='../ic'\n initfile(2)='../ic_fine'|" \
        -e 's/^ levelmax=6$/ levelmax=7/' \
        -e 's/^ ngridtot=60000$/ ngridtot=120000\n nexpand=2*0/' \
        -e "/^&PHYSICS_PARAMS/i\\&REFINE_PARAMS\n ic_refmap_fixed=.true.\n ivar_refine=0\n m_refine=2*0.0\n r_refine=2*0.25\n x_refine=2*$x_refine\n y_refine=2*$y_refine\n z_refine=2*$z_refine\n exp_refine=2*16.0\n a_refine=2*1.0\n b_refine=2*1.0\n/" \
        -e "s/^ fdm_use_hjm=.false.$/ fdm_use_hjm=$hjm\n fdm_first_wave_level=7\n fdm_kinetic=$kinetic\n fdm_courant=$courant\n fdm_wave_courant=$wave_courant\n fdm_cn_tol=$cn_tol\n fdm_hybrid=$hybrid\n fdm_refine_matched=.true./" \
        "$source_run/positive_64/effective.nml" > "$name/effective.nml"
    for setting in 'cosmo=.true.' 'pic=.false.' 'hydro=.true.' 'poisson=.true.' 'sink=.false.' \
        'use_fdm=.true.' 'use_fftw=.true.' 'cooling=.false.' 'metal=.false.' 'rt=.false.' \
        'dust_mass_enabled=.false.' 'levelmin=6' 'levelmax=7' 'nstepmax=4' "nsubcycle=$substeps,1" \
        "fdm_use_hjm=$hjm" 'fdm_first_wave_level=7' "fdm_kinetic=$kinetic" "fdm_courant=$courant" "fdm_wave_courant=$wave_courant" "fdm_cn_tol=$cn_tol" "fdm_hybrid=$hybrid" 'fdm_refine_matched=.true.' \
        'ic_refmap_fixed=.true.' 'ivar_refine=0' 'r_refine=2*0.25' 'exp_refine=2*16.0' \
        "x_refine=2*$x_refine" "y_refine=2*$y_refine" "z_refine=2*$z_refine" \
        'noutput=1' 'aout=1.1' 'tout=1.0d100' \
        'foutput=1000000000' 'fbackup=1000000000' "initfile(1)='../ic'" "initfile(2)='../ic_fine'"; do
        grep -Fxq " $setting" "$name/effective.nml"
    done
done
namelists=()
runs=()
for name in "${cases[@]}"; do
    namelists+=("$name/effective.nml")
    runs+=("$name/run.log")
done
sha256sum job.sbatch revision.txt check_fdm_clock.py check_fdm_interface_flux.py output_policy.txt binary_origin.txt executable.sha256 ic/ic_* ic_fine/ic_* \
    "${namelists[@]}" "$build/$manifest" > inputs.sha256
for name in "${cases[@]}"; do
    (
        cd "$name"
        srun --mpi=pmi2 --ntasks="$ranks" --cpus-per-task=1 --cpu-bind=cores \
            "$build/ramses_final3d" effective.nml > run.log 2>&1
        grep -Fq 'Run completed' run.log
        grep -Fq 'FFT direct solve DONE' run.log
        if grep -Eiq 'failed to converge|NaN/Inf detected|Aborting|No more free' run.log; then exit 1; fi
        shopt -s nullglob
        snapshots=(output_[0-9]* backup_[0-9]*)
        test "${#snapshots[@]}" -eq 0
    )
done
require_background=0
if grep -aFq RAR_FDM_POISSON_BACKGROUND_V1 "$build/ramses_final3d"; then require_background=1; fi
"${py[@]}" - "$substeps" "$clock_mode" "$remote_credits" "$unequal_steps" "$ranks" "$require_background" <<'PY' > clock.json
import json
from pathlib import Path
import re
import sys

from check_fdm_clock import audit
from check_fdm_interface_flux import audit_flux, audit_subcycles

report = {}
children = int(sys.argv[1])
verify = sys.argv[2] in ('verify', 'verify-fine', 'verify-flux')
require_child_limit = sys.argv[2] == 'verify-fine'
verify_subcycle = sys.argv[2].startswith('verify-subcycle')
require_remote_credits = sys.argv[3] == '1'
require_unequal_steps = sys.argv[4] == '1'
mpi_ranks = int(sys.argv[5])
require_background = sys.argv[6] == '1'
require_flux = sys.argv[2] == 'verify-flux' or verify_subcycle
cases = ('all_wave',) if require_child_limit else ('hjm_wave',) if require_flux else ('all_wave', 'hjm_wave')
for name in cases:
    lines = (Path(name) / "run.log").read_text().splitlines()
    counts = [int(match[1]) for line in lines if (match := re.search(r"Level\s+7 has\s+(\d+) grids", line))]
    if not any(0 < n < 64**3 for n in counts):
        raise ValueError(f"{name} did not exercise a partial L7 mesh")
    records = [line.split("RAR_FDM_CLOCK_V1", 1)[1].split() for line in lines if "RAR_FDM_CLOCK_V1" in line]
    steps = sum(int(row[1]) == 6 for row in records)
    result = audit(lines, 6, steps)
    levels = result["levels"]
    mode = "hjm" if name == "hjm_wave" else "wave"
    if (steps < 2 or set(levels) != {6, 7} or levels[6]["representation"] != mode
            or levels[7]["representation"] != "wave" or levels[7]["calls"] != steps * children):
        raise ValueError(f"{name} did not complete the requested two-level paths")
    if verify:
        committed = [
            line.split("RAR_FDM_COMMITTED_DT_V1", 1)[1].split()
            for line in lines if "RAR_FDM_COMMITTED_DT_V1" in line
        ]
        expected = [(str(step), str(level)) for step in range(steps) for level in (6, 7)]
        actual = [tuple(row[:2]) for row in committed]
        if actual != expected:
            raise ValueError(f"{name} did not commit exactly once per level, parent first")
        gas = {tuple(row[:2]): float(row[9]) for row in records}
        if not result["matched"] or any(float(row[2]) != gas[tuple(row[:2])] for row in committed):
            raise ValueError(f"{name} used different FDM and gas intervals")
        if not require_child_limit and len(set(gas.values())) < 2:
            raise ValueError(f"{name} never changed the shared interval")
        if require_child_limit and not any(
            int(row[1]) == 6 and float(row[8]) > float(row[9]) for row in records
        ):
            raise ValueError(f"{name} did not exercise a stricter fine-level CFL")
    if require_flux:
        result["interface_half_drifts"] = audit_flux(lines, steps, 7, half_drifts_per_step=2*children)
    if verify_subcycle:
        if not result["matched"]:
            raise ValueError("The subcycled FDM and gas clocks did not agree")
        result["subcycle_parent_commits"] = audit_subcycles(lines, records, steps, 6, result["interface_half_drifts"])
        if require_unequal_steps and not any(
            abs(commit["child_dt"][0] - commit["child_dt"][1]) > 1.e-10*commit["parent_dt"]
            for commit in result["subcycle_parent_commits"]
        ):
            raise ValueError("The phase-limited fixture did not exercise unequal child intervals")
    if require_remote_credits:
        remote = [line.split("RAR_FDM_REMOTE_CREDIT_V1", 1)[1].split()
                  for line in lines if "RAR_FDM_REMOTE_CREDIT_V1" in line]
        expected = [(record["step"], record["level"]) for record in result["interface_half_drifts"]]
        if [tuple(map(int, row[:2])) for row in remote] != expected:
            raise ValueError("Incomplete remote credit records")
        faces = [int(row[2]) for row in remote]
        masses = [float(row[3]) for row in remote]
        if min(faces) <= 0 or not min(masses) > 0:
            raise ValueError("The MPI fixture did not exercise nonzero remote parent credits")
        result["remote_faces_per_half_drift"] = faces
        result["remote_unsigned_mass_per_half_drift"] = masses
    if require_background:
        mean_by_step = {}
        fine_cycles = set()
        for line in lines:
            if "RAR_FDM_POISSON_BACKGROUND_V1" not in line:
                continue
            step, level, cycle, value = line.split("RAR_FDM_POISSON_BACKGROUND_V1", 1)[1].split()
            step, level, cycle, value = int(step), int(level), int(cycle), float(value)
            if level == 6 and cycle == 1:
                mean_by_step[step] = value
            elif level == 7 and 1 <= cycle <= children:
                fine_cycles.add((step, cycle))
            else:
                raise ValueError(f"Unexpected Poisson solve in {line}")
            # The distributed synthetic fixture uses total matter normalized to unity.
            if not 0.999999 < value < 1.000001 or value != mean_by_step.get(step):
                raise ValueError(f"Inconsistent periodic background in {line}")
        missing = {(step, cycle) for step in range(steps) for cycle in range(1, children+1)} - fine_cycles
        if missing:
            raise ValueError(f"{name} missed fine Poisson background records {sorted(missing)}")
        result["poisson_background"] = dict(base_by_step=mean_by_step,
                                             fine_cycles=[list(entry) for entry in sorted(fine_cycles)])
    report[name] = dict(result, mpi_ranks=mpi_ranks, refined_oct_counts=sorted(set(counts)),
                        committed_intervals_verified=verify or verify_subcycle)
print(json.dumps(report, indent=2, allow_nan=False))
PY
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 clock.json "${runs[@]}" > artifacts.sha256
echo FDM_AMR_CLOCK_REPRODUCTION_MEASURED > COMPLETE
