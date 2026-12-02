#!/bin/bash
#SBATCH --job-name=rar-g434-density-reader
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=256G
#SBATCH --time=01:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_density_reader_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_density_reader_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0

project=/home/kjhan/BackUP/rar
base=/gpfs/kjhan/RAR_QUMOND
ic=$base/initial_conditions/lcdm_g434_multifluid_l12_1594575
template=$project/configs/lcdm_grafic_n256_reader_preflight_20261103.nml.in
build=$base/builds/rar_ic_density_diag_20261111
root=$base/runs/lcdm_g434_l12_density_reader_${SLURM_JOB_ID:?}
source_revision=632d466645a66dabb79f8349cd7a8b0224cbeefa
executable_sha=1f9b29d95bfbc2e5c7f83948a6d2cd011640366c3ad493178c562c65d5fab4e5
template_sha=b8782fd4e0e06eae478c97d4206c22a10370c0b9747d2187eca9a15ac56658fd

module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
test -f "$build/COMPLETE"
test -f "$ic/COMPLETE"
grep -Fxq 'generation=complete' "$ic/COMPLETE"
grep -Fxq "commit $source_revision" "$build/source.txt"
free_bytes=$(df -B1 "$base" | awk 'END {print $4}')
test "$free_bytes" -ge 536870912000
mkdir "$root"
trap 'touch "$root/FAILED"' ERR
cp -p "$0" "$root/job.sbatch"
cp -p "$build/ramses_final3d" "$root/ramses_final3d"
cp -p "$template" "$root/template.nml.in"
(cd "$root" && printf '%s  %s\n' "$executable_sha" ramses_final3d "$template_sha" template.nml.in |
    sha256sum -c --status)
printf '%s\n' "$source_revision" > "$root/solver_revision.txt"
awk '$2 ~ /^\.\/ics\/level_0(08|09|10|11|12)\/ic_(refmap|deltab|vel[bc][xyz]|posc[xyz]|pvar_00001)$/ {print}' \
    "$ic/artifacts.sha256" > "$root/selected_inputs.sha256"
test "$(awk 'END {print NR}' "$root/selected_inputs.sha256")" -eq 60
(cd "$ic" && sha256sum -c "$root/selected_inputs.sha256" --status)

for level in 8 9 10 11 12; do
    printf -v padded '%03d' "$level"
    ln -s "$ic/ics/level_$padded" "$root/ic$level"
done

# Keep the tested group 205 hydro reader physics and output schedule.
# The extra rank and memory headroom covers the larger level-12 region.
# Fixed capacities turn insufficient headroom into an explicit failed run.
awk '
  /initfile\(1\)=/ {for (i=1;i<=5;i++) printf "  initfile(%d)=\047ic%d\047\n", i, i+7; next}
  /nsubcycle=/ {print "  nsubcycle=1,2,2,2,2,2,2,2,2,2,2,2"; next}
  /levelmax=/ {print "  levelmax=12"; next}
  /boxlen=/ {print "  boxlen=1.0"; next}
  /ngridmax=/ {print "  ngridmax=5000000\n  ngridmax_auto=.false."; next}
  /ngridtot=/ {print "  ngridtot=40000000"; next}
  /npartmax=/ {print "  npartmax=32000000\n  npartmax_auto=.false."; next}
  /nparttot=/ {print "  nparttot=256000000"; next}
  /m_refine=/ {print "  ivar_refine=0\n  ic_refmap_fixed=.true.\n  m_refine=100*-1."; next}
  {print}
' "$root/template.nml.in" > "$root/effective.nml"

for setting in 'cosmo=.true.' 'hydro=.true.' 'pic=.true.' 'poisson=.true.' \
    'sink=.false.' 'rt=.false.' 'dust_mass_enabled=.false.' 'cooling=.false.' \
    'metal=.false.' 't_star=0.0' 'eps_star=0.0' 'use_fftw=.true.' 'use_mond=.false.' \
    'levelmin=8' 'levelmax=12' 'boxlen=1.0' 'ivar_refine=0' 'ic_refmap_fixed=.true.' \
    'nstepmax=0' 'noutput=1' 'aout=1.1' 'tout=1.0d100' \
    'foutput=1000000000' 'fbackup=1000000000' 'abort_on_mg_nonconvergence=.true.'; do
    grep -Fxq "  $setting" "$root/effective.nml"
done
printf '%s\n' "$root/effective.nml" > "$root/effective_namelist_path.txt"
printf 'purpose=level-12 hydro initialization density diagnostic\nnstepmax=0 (initial coarse step possible)\nnoutput=1; aout=1.1; tout=1.0d100; foutput=fbackup=1000000000\nexpected_RAMSES_dumps=0\nminimum_free_bytes=536870912000\nfree_bytes_before=%s\n' \
    "$free_bytes" > "$root/output_policy.txt"
(cd "$root" && sha256sum ramses_final3d effective.nml template.nml.in job.sbatch solver_revision.txt \
    effective_namelist_path.txt output_policy.txt selected_inputs.sha256 > inputs.sha256)

export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export RAR_AMR_MAP_DIAGNOSTICS=1 RAR_IC_DENSITY_DIAGNOSTICS=1
(cd "$root" && srun --mpi=pmi2 --ntasks=8 --cpu-bind=cores ./ramses_final3d effective.nml > run.log 2>&1)
for marker in 'Run completed' 'IC/namelist omega_b consistent' \
    'FFTW3 CPU direct Poisson solver enabled' 'FFT direct solve DONE' 'IC refinement map fixed'; do
    grep -Fq "$marker" "$root/run.log"
done
if grep -Eiq 'ERROR:|FATAL:|Aborting|GRID_CAPACITY_FIXED|GRID_GROW|WARN: Fine multigrid Poisson failed to converge|NaN/Inf detected|NaN detected|Floating point exception|segmentation fault|\[RAR_AMR_MAP\] source=density' "$root/run.log"; then
    exit 1
fi
if compgen -G "$root/output_[0-9]*" >/dev/null || compgen -G "$root/backup_[0-9]*" >/dev/null; then
    exit 1
fi
awk '
    /NaN_CHK/ {
        found++
        line=$0
        for (i=1;i<=3;i++) {
            if (!match(line, /=[[:space:]]*[+-]?[0-9]+/)) exit 1
            value=substr(line, RSTART+1, RLENGTH-1)+0
            if (value != 0) exit 1
            line=substr(line, RSTART+RLENGTH)
        }
    }
    END {if (!found) exit 1}
' "$root/run.log"
grep -F '[RAR_IC_DENSITY] level=' "$root/run.log" > "$root/density_floor_all_passes.txt"
# init_refine initializes gas during each refinement pass, then runs init_flow
# once more on the finished mesh. Retain the last observation at each level.
for level in 8 9 10 11 12; do
    grep -Eq "Level[[:space:]]+$level has[[:space:]]+[1-9][0-9]* grids" "$root/run.log"
    grep -Fq "[RAR_IC_DENSITY] level=$level " "$root/density_floor_all_passes.txt"
    grep -F "[RAR_IC_DENSITY] level=$level " "$root/density_floor_all_passes.txt" | tail -n 1
done > "$root/density_floor_final_pass.txt"
(cd "$root" && sha256sum -c inputs.sha256 --status &&
    sha256sum inputs.sha256 run.log density_floor_all_passes.txt density_floor_final_pass.txt > artifacts.sha256 &&
    sha256sum -c artifacts.sha256 --status)
printf 'diagnostic=complete\nphysics_review=required\nRAMSES_dumps=0\n' > "$root/COMPLETE"
