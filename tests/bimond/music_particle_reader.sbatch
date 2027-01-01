#!/bin/bash
#SBATCH --job-name=rar-bimond-g451-reader
#SBATCH --partition=debug,normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=4G
#SBATCH --time=00:06:00
#SBATCH --nice=100
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/bimond_g451_reader_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/bimond_g451_reader_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
phase=$base/analysis/bimond_g451_phases_1920970
build=$base/builds/bimond_rational_1764160
archive=$base/runs/bimond_rational_restart_1764161
py=/home/kjhan/miniconda3/bin/python
rev=$1
[[ $# == 1 && $rev =~ ^[a-f0-9]{40}$ && $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 1 ]]
show(){ git -C "$repo" show "$rev:$1"; }
cmp "$0" <(show tests/bimond/music_particle_reader.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
(cd "$phase"; test ! -e FAILED; grep -Fxq BIMOND_G451_PHASES_VERIFIED COMPLETE
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
(cd "$build"; grep -Fxq BUILD_COMPLETE COMPLETE; sha256sum --strict --status -c payload.sha256)
(cd "$archive"; grep -Fxq RATIONAL_RESTART_VERIFIED COMPLETE
 sha256sum --strict --status -c executable.sha256
 cd full; sha256sum --strict --status -c inputs.sha256)
free=$(df -B1 --output=avail "$base" | tail -1)
(( free > 256*1024**2 ))
out=$base/runs/bimond_g451_reader_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'printf "%s\n" "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" >revision.txt
for f in music_particle_input chart_particles chart_cells test_chart_fft verify_bimond_two_sector; do
    show "tests/bimond/$f.py" >"$f.py"
done
show provenance/tools/analyze_qumond_spherical_reference.py >analyze_qumond_spherical_reference.py
cmp test_chart_fft.py "$phase/test_chart_fft.py"
for f in chart.so direct.so; do ln -s "$phase/$f" "$f"; done
sed -e 's/^ nstepmax=4$/ nstepmax=0/; s/^ aout=1.1$/ aout=1.0/; s/^ foutput=1$/ foutput=1000000000/' \
    -e 's/^ levelmin=4$/ levelmin=5/; s/^ levelmax=4$/ levelmax=5/; s/^ bimond_output_fields=\.true\.$/ bimond_output_fields=.false./' \
    -e "/^&INIT_PARAMS$/a\\ filetype='ascii'" \
    "$archive/full/effective.nml" >effective.nml
for field in 'cosmo=.false.' 'pic=.true.' 'poisson=.true.' 'hydro=.false.' 'sink=.false.' 'static=.false.' \
    'nrestart=0' 'nstepmax=0' 'nremap=0' 'levelmin=5' 'levelmax=5' 'boxlen=1.0' 'bimond_rational=.true.' \
    'use_bimond=.true.' 'bimond_twin_matter=.true.' 'bimond_output_fields=.false.' 'noutput=1' 'aout=1.0' \
    'tout=1.0d100' 'foutput=1000000000' 'fbackup=1000000000' "outformat='hdf5'" "filetype='ascii'" 'use_fftw=.true.'; do
    grep -Fxq " $field" effective.nml
done
{
    realpath effective.nml
    echo 'Dual-species input reader check with an intentional step-zero dump at a=1 in the unit box.'
    echo 'The input amplitudes are chosen for numeric visibility. The check compares only initial particle states.'
    echo 'One snapshot up to 32 MiB. The input file and logs fit in an additional 64 MiB. Zero backups.'
    echo "Free bytes $free."
} >output_policy.txt
cat output_policy.txt
sha256sum "$phase/"{COMPLETE,artifacts.sha256,inputs.sha256,revisions.txt,common.npz,relative.npz,comparison.json} \
    "$build/"{COMPLETE,payload.sha256,ramses_final3d} "$archive/"{COMPLETE,executable.sha256,full/effective.nml} \
    >parents.sha256
sha256sum job.sbatch revision.txt output_policy.txt parents.sha256 effective.nml *.py *.so >setup.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE
module purge
module load gnu14 openmpi5 fftw/3.3.10
env -u LD_LIBRARY_PATH "$py" -IsB music_particle_input.py prepare "$phase" .
test "$(stat -c %s ic_part)" -le 33554432
sha256sum ic_part input.json >reader_inputs.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
while IFS= read -r key; do unset "$key"; done < <(compgen -e RAR_ || true)
srun --exact --mpi=pmi2 --ntasks=1 --cpus-per-task=1 --cpu-bind=cores --kill-on-bad-exit=1 \
    "$build/ramses_final3d" effective.nml </dev/null >run.log 2>&1
grep -Fq 'Run completed' run.log
if grep -Eiq 'ERROR:|failed to converge|NaN/Inf detected' run.log; then exit 1; fi
test "$(find . -maxdepth 1 -type d -name 'output_*' | wc -l)" -eq 1
test -z "$(find . -maxdepth 1 -type d -name 'backup_*' -print -quit)"
grep -Fxq 00001 output_00001/COMPLETE
test "$(stat -c %s output_00001/data_00001.h5)" -le 33554432
env -u LD_LIBRARY_PATH "$py" -IsB music_particle_input.py assess . >reader.json
sha256sum --strict --status -c reader_inputs.sha256 setup.sha256 parents.sha256
sha256sum reader_inputs.sha256 setup.sha256 run.log reader.json output_00001/data_00001.h5 >artifacts.sha256
echo BIMOND_G451_PARTICLE_READER_VERIFIED >COMPLETE
