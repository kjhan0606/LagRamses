#!/bin/bash
#SBATCH --job-name=rar-q-g434-secant
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem=192G
#SBATCH --time=02:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/qumond_g434_secant_guess_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/qumond_g434_secant_guess_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?full source revision}
runner=provenance/tools/qumond_g434_secant_guess.sbatch
cmp "$0" <(git -C "$repo" show "$rev:$runner")
parent=$base/runs/qumond_g434_sources_1765622
fft=$base/builds/qumond_g434_fft_1764118
restart=$base/runs/rar_hilbert_restore_1763964
verified=$base/runs/qumond_mpi_stellar_1763434
objects=$base/builds/paired_fft_1760792/source/bin
(cd "$parent"; grep -Fxq G434_QUMOND_ADAPTIVE_CHECKPOINT_VERIFIED COMPLETE; sha256sum -c --status artifacts.sha256 inputs.sha256 checkpoint.sha256)
(cd "$fft"; grep -Fxq G434_ADAPTIVE_MPI_FFT_RELINK_VERIFIED COMPLETE; sha256sum -c --status artifacts.sha256 reference_objects.sha256)
cmp "$parent/ramses_final3d" "$fft/ramses_final3d"
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 2147483648
root=$base/runs/qumond_g434_secant_guess_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
printf '%s\n' "$rev" > revision.txt
cp "$0" job.sbatch
mkdir -p patch/lagRamses
for name in qumond_composite_runtime.f90 amr_index.h; do git -C "$repo" show "$rev:patch/lagRamses/$name" > "patch/lagRamses/$name"; done
cmp "$restart/patch/lagRamses/amr_index.h" patch/lagRamses/amr_index.h
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
mpiifx --version > compiler.txt
cmp compiler.txt "$fft/compiler.txt"
/home/kjhan/miniconda3/bin/python -B - "$fft" "$restart" "$verified" "$objects" > build.log 2>&1 <<'PY'
from pathlib import Path
import shlex,subprocess,sys
fft,restart,verified,objects=map(Path,sys.argv[1:])
command=shlex.split(next(line for line in (verified/'build.log').read_text().splitlines()
                         if line.startswith('mpiifx ') and line.endswith(' -o qumond_composite_runtime.o')))
command[1:1]=[f'-I{restart}',f'-I{verified}',f'-I{objects}']
print(shlex.join(command),flush=True)
subprocess.run(command,check=True)
link=shlex.split([line for line in (fft/'build.log').read_text().splitlines()
                  if line.startswith('mpiifx ') and ' -o ramses_final3d ' in line][-1])
assert sum(Path(arg).name=='qumond_composite_runtime.o' for arg in link)==1
for index,arg in enumerate(link):
    if Path(arg).name=='qumond_composite_runtime.o': link[index]='qumond_composite_runtime.o'
    elif arg.endswith('.o') and not Path(arg).is_absolute(): link[index]=str(fft/arg)
print(shlex.join(link),flush=True)
subprocess.run(link,check=True)
PY
grep -aFq RAR_QUMOND_SECANT_GUESS_V1 ramses_final3d
for arm in control secant; do
    mkdir "$arm" "$arm/output_00004"
    for file in COMPLETE data_00004.h5 info_00004.txt; do ln -s "$parent/output_00004/$file" "$arm/output_00004/$file"; done
    for name in ic8 ic9 ic10 ic11 ic12 ssp; do ln -s "$parent/$name" "$arm/$name"; done
    sed -e 's/^ nrestart=3$/ nrestart=4/' -e 's/^ nstepmax=72$/ nstepmax=74/' -e 's/^ foutput=72$/ foutput=1000000000/' "$parent/effective.nml" > "$arm/effective.nml"
    for setting in 'cosmo=.true.' 'hydro=.true.' 'pic=.true.' 'sink=.true.' 'poisson=.true.' 'use_mond=.true.' 'use_fftw=.true.' 'nrestart=4' 'nstepmax=74' 'noutput=1' 'aout=1.1' 'tout=1.0d100' 'foutput=1000000000' 'fbackup=1000000000' 'levelmin=8' 'levelmax=13' 'nsubcycle=6*1' 'rt=.false.' 'dust_mass_enabled=.false.'; do grep -Fxq "$setting" <(sed 's/^[[:space:]]*//' "$arm/effective.nml"); done
done
cmp control/effective.nml secant/effective.nml
git -C "$repo" show "$rev:provenance/tools/qumond_g434_secant_guess.py" > compare.py
for name in check_qumond_cosmo_step check_grafic_zoom_reader; do git -C "$repo" show "$rev:tests/$name.py" > "$name.py"; done
printf '%s\n' 'Matched-hardware full Group 434 restart from z85.87, two common 0.085 intervals each. The two arms differ only in secant predictor state.' \
    "Effective decks $root/{control,secant}/effective.nml. noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1e9, no new snapshots or backups. Available bytes=$free budget=2 GiB." > output_policy.txt
cat output_policy.txt
sha256sum job.sbatch revision.txt build.log compiler.txt patch/lagRamses/* ramses_final3d *.py output_policy.txt {control,secant}/effective.nml "$parent/checkpoint.sha256" "$fft/artifacts.sha256" > inputs.sha256
while IFS= read -r flag; do unset "$flag"; done < <(compgen -e RAR_ || true)
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_STELLAR_PIC=1 RAR_QUMOND_STELLAR_SOURCES=1 RAR_NATIVE_PARTICLE_ROLE=baryon
export RAR_QUMOND_SINK_SOURCES=1 RAR_QUMOND_FRESH_SINK=1 RAR_GLOBAL_INVENTORY=1
export RAR_QUMOND_FFT_PRECOND=1 RAR_QUMOND_EVOLVE_DT=0.085 RAR_COOLING_FRW_INTEGRAL=1
export RAR_QUMOND_MPI_FFT=1 RAR_QUMOND_COMPOSITE_REGRID=1 RAR_QUMOND_ZOOM_TRACER=1
export RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.000244140625 RAR_NATIVE_SINK_CLOUD_WIDTH=0.000244140625
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$root/control/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$root/control/ssp/snia_effective_ssp_runtime.nml"
export RAR_QUMOND_GUESS_SAMPLE=1
for arm in control secant; do
    export RAR_QUMOND_SECANT_GUESS=0
    if [[ $arm == secant ]]; then export RAR_QUMOND_SECANT_GUESS=1; fi
    TIMEFORMAT='elapsed_seconds=%R'
    (cd "$arm"; { time srun --mpi=pmi2 --ntasks=16 --distribution=block:block --cpu-bind=cores --output=rank_%t.log --error=rank_%t.log ../ramses_final3d effective.nml </dev/null; } > launcher.log 2> timing.txt)
    for file in "$arm"/rank_*.log; do if grep -Eiq 'ERROR:|FATAL:|did not converge|failed to converge|NaN/Inf detected|MPI_ABORT' "$file"; then exit 1; fi; done
    shopt -s nullglob
    outputs=("$arm"/output_[0-9]*); backups=("$arm"/backup_[0-9]*)
    test "${#outputs[@]}" = 1 && test "${#backups[@]}" = 0
    test -L "$arm/output_00004/data_00004.h5"
done
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B compare.py > comparison.json
sha256sum -c --status inputs.sha256
sha256sum inputs.sha256 comparison.json {control,secant}/{timing.txt,rank_*.log} > artifacts.sha256
echo G434_QUMOND_SECANT_GUESS_MEASURED > COMPLETE
