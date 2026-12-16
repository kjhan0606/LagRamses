#!/bin/bash
#SBATCH --job-name=rar-fdm-amr-spatial
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=24G
#SBATCH --time=01:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/fdm_amr_spatial_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/fdm_amr_spatial_%j.err
set -Eeuo pipefail
umask 077

repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?Pass the analysis revision}
seed_job=${2:-}
if [[ -n "$seed_job" ]]; then [[ "$seed_job" =~ ^[1-9][0-9]*$ ]]; fi
reference=$base/runs/fdm_amr_interface_1765919
temporal=$base/runs/fdm_amr_temporal_1765993
modes=$base/runs/fdm_grafic_phase_1764758
existing=$base/runs/fdm_spatial_convergence_1765652
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/fdm_amr_spatial.sbatch")
for run in "$reference" "$temporal"; do
    (cd "$run" && sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
done
(cd "$modes" && sha256sum --strict --status -c inputs.sha256)
(cd "$existing" && sha256sum --strict --status -c inputs.sha256)
grep -Fxq FDM_AMR_TEMPORAL_MEASURED "$temporal/COMPLETE"
binary=$(awk '$2 ~ /\/ramses_final3d$/ {print $2}' "$temporal/inputs.sha256")
[[ "$binary" == "$base/builds/bimond_rational_1765870/ramses_final3d" && -x "$binary" ]]
free=$(df -B1 --output=avail "$base/runs" | tail -1)
test "$free" -gt 5368709120
root=$base/runs/fdm_amr_spatial_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" archive "$rev" tests/{check_fdm_clock,check_fdm_grafic_phase,check_grafic_zoom_reader}.py \
    provenance/tools/{fdm_amr_interface,fdm_spatial_convergence,fdm_phase_velocity_response,fdm_timestep_convergence,rar_zoom_source,ramses_snapshot_units,lcdm_g205_spatial_refinement_z49,analyze_qumond_spherical_reference}.py | tar -xf -
ln -s "$temporal/quarter_step" mesh64
ln -s "$reference/hjm_subcycle" mesh64_initial

module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
for name in ${!RAR_@}; do unset "$name"; done
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1
export RAR_FDM_CLOCK=1 RAR_FDM_HJM_SUBCYCLE=1 PYTHONPATH=$root/tests
py=(env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB)

if [[ -n "$seed_job" ]]; then
    seed=$base/runs/fdm_amr_spatial_$seed_job
    (cd "$seed" && sha256sum --strict --status -c inputs.sha256)
    for n in 32 128; do
        mkdir "mesh$n"
        ln -s "$seed/mesh$n"/{ic,ic_fine} "mesh$n/"
    done
else
    mkdir -p mesh32/{ic,ic_fine} mesh128/{ic,ic_fine} generated256/ic
    "${py[@]}" provenance/tools/fdm_spatial_convergence.py init "$modes" mesh32 32 --amplitude-scale 1000
    "${py[@]}" provenance/tools/fdm_spatial_convergence.py init "$modes" generated256 256 --amplitude-scale 1000
    cp "$existing"/positive_64/ic/ic_* mesh32/ic_fine/
    cp "$existing"/positive_128/ic/ic_* mesh128/ic/
    mv generated256/ic/ic_* mesh128/ic_fine/
    rmdir generated256/ic generated256
    "${py[@]}" - <<'PY'
from pathlib import Path
import struct
for n in (32, 128):
    for folder, size, active in (("ic", n, True), ("ic_fine", 2*n, False)):
        path = Path(f"mesh{n}") / folder
        with (path / "ic_deltab").open("rb") as stream:
            header = stream.read(56)
        assert len(header) == 56 and struct.unpack_from("<4i", header) == (48, size, size, size)
        length = struct.pack("<i", 4*size**2)
        empty = bytes(4*size**2)
        slab = bytearray(empty)
        if active:
            for y in range(5*n//16, 9*n//16):
                for x in range(3*n//8, 5*n//8):
                    struct.pack_into("<f", slab, 4*(size*y+x), 1.)
        filled = length + bytes(slab) + length
        blank = length + empty + length
        with (path / "ic_refmap").open("xb") as output:
            output.write(header)
            for z in range(size):
                output.write(filled if active and 3*n//8 <= z < 5*n//8 else blank)
PY
fi

printf '%s\n' 'Fixed patch at base dimensions 32, 64 and 128. The base-64 run is reused from Grammar 1765993.' \
    'The two new arms each write an initial and a final dump. noutput=2, aout=0.009899999778717757,0.0101.' \
    'The initial threshold writes the initial state at a~0.01. Both tout entries and periodic counters suppress other outputs.' \
    'Estimated HDF5 payload is 2 x 8.5 MB and 2 x 540 MB, about 1.10 GB total. Zero backups.' \
    'The caps are 32 MiB per smaller file and 750 MiB per larger file. The launch requires 5 GiB free including IC and masks.' \
    "Free bytes before launch: $free." > output_policy.txt
for n in 32 128; do
    first=5
    last=6
    grids=24000
    if (( n == 128 )); then first=7; last=8; grids=480000; fi
    target=mesh$n/effective.nml
    sed -e "s/^ levelmin=6$/ levelmin=$first/" \
        -e "s/^ levelmax=7$/ levelmax=$last/" \
        -e "s/^ fdm_first_wave_level=7$/ fdm_first_wave_level=$last/" \
        -e "s/^ ngridtot=120000$/ ngridtot=$grids/" \
        -e "s|^ initfile(1)='../ic'$| initfile(1)='ic'|" \
        -e "s|^ initfile(2)='../ic_fine'$| initfile(2)='ic_fine'|" \
        -e 's/^ noutput=1$/ noutput=2/' \
        -e 's/^ aout=0.0101$/ aout=0.009899999778717757,0.0101/' \
        -e 's/^ tout=1.0d100$/ tout=1.0d100,1.0d100/' mesh64/effective.nml > "$target"
    for value in "levelmin=$first" "levelmax=$last" "fdm_first_wave_level=$last" "ngridtot=$grids" \
        'aexp_step_limit=0.00078125' 'nstepmax=32' 'noutput=2' 'match_aout=.true.' \
        'aout=0.009899999778717757,0.0101' 'tout=1.0d100,1.0d100' 'fbackup=1000000000' 'foutput=1000000000' \
        'cosmo=.true.' 'hydro=.true.' 'poisson=.true.' 'pic=.false.' 'sink=.false.' 'rt=.false.' \
        'cooling=.false.' 'metal=.false.' 't_star=0.0' 'eps_star=0.0' 'dust_mass_enabled=.false.' \
        'nsubcycle=2,1' 'use_fftw=.true.' 'abort_on_mg_nonconvergence=.true.' \
        'fdm_use_hjm=.true.' 'fdm_cn_tol=1.0d-13' 'ic_refmap_fixed=.true.' \
        "initfile(1)='ic'" "initfile(2)='ic_fine'"; do
        grep -Fxq " $value" "$target"
    done
    printf 'effective=%s/%s\n' "$root" "$target" >> output_policy.txt
done
sha256sum "$binary" "$reference/artifacts.sha256" "$temporal/artifacts.sha256" "$existing/inputs.sha256" \
    "$modes/signed_modes.json" job.sbatch revision.txt output_policy.txt \
    {mesh32,mesh128}/{effective.nml,ic/ic_*,ic_fine/ic_*} provenance/tools/*.py tests/*.py > inputs.sha256
cat output_policy.txt
for n in 32 128; do
    (
        cd "mesh$n"
        test -s ic/ic_deltab
        test -s ic_fine/ic_deltab
        srun --mpi=pmi2 --ntasks=1 --cpus-per-task=1 --cpu-bind=cores "$binary" effective.nml > run.log 2>&1
        grep -Fq 'Run completed' run.log
        grep -Fq 'FFT direct solve DONE' run.log
        if grep -Eiq 'FDM WARNING|FATAL|ERROR:|failed to converge|NaN/Inf detected|Aborting' run.log; then exit 1; fi
        shopt -s nullglob
        snapshots=(output_[0-9]*)
        backups=(backup_[0-9]*)
        test "${#snapshots[@]}" -eq 2
        test "${#backups[@]}" -eq 0
        cap=32
        if (( n == 128 )); then cap=750; fi
        for id in 00001 00002; do
            test -f "output_$id/COMPLETE"
            test "$(stat -c %s "output_$id/data_$id.h5")" -le "$((cap*1024*1024))"
        done
    )
done
"${py[@]}" provenance/tools/fdm_amr_interface.py "$root" 0.0101 --spatial > convergence.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 convergence.json {mesh32,mesh128}/{run.log,output_*/data_*.h5,output_*/dm_run_provenance_*.txt} > artifacts.sha256
echo FDM_AMR_SPATIAL_MEASURED > COMPLETE
