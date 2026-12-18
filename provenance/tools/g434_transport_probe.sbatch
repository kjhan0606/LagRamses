#!/bin/bash
#SBATCH --job-name=rar-g434-probe
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_transport_probe_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_transport_probe_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g434_transport_probe.sbatch")
out=$base/runs/g434_transport_probe_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" > revision.txt
prior=$base/runs/qumond_g434_sources_1764616
grep -Fxq G434_QUMOND_ADAPTIVE_CHECKPOINT_VERIFIED "$prior/COMPLETE"
grep -Fxq f0bb483b961f4244e21678eda101d351d14133b2 "$prior/revision.txt"
cp "$prior/ramses_final3d" .
echo 'e2aaca51c3b2d275f1e99617ce53e96099bf045060550e9f5946583a504b8286  ramses_final3d' | sha256sum -c -
git -C "$repo" archive "$rev" -- tests/{check_qumond_cosmo_step.py,check_grafic_zoom_reader.py,qumond_cosmo_step.nml.in} provenance/tools/g434_transport_probe.py | tar -xf -
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
while IFS= read -r key; do unset "$key";done < <(compgen -e RAR_ || true)
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_COMPOSITE_EXPORT=1 RAR_QUMOND_EVOLVE_DT=0.02
python=(env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE PYTHONPATH="$out/tests" /home/kjhan/miniconda3/bin/python -sB provenance/tools/g434_transport_probe.py)
"${python[@]}" prepare
echo "Newtonian gas diagnostic, L3-L5, 1 step, no stars, sinks, cooling, metals, dust or RT.
noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1e9, zero dumps, zero backups, 0 bytes. free_bytes=$free" > output_policy.txt
sha256sum job.sbatch revision.txt ramses_final3d tests/* provenance/tools/*.py */effective.nml */ic?/ic_* > inputs.sha256
for name in constant sine boost reverse linear flat;do
    (cd "$name"
     echo "$PWD/effective.nml" >> "$out/output_policy.txt"
     for field in noutput=1 aout=1.1 tout=1.0d100 foutput=1000000000 fbackup=1000000000 nstepmax=1 use_mond=.false. cosmo=.true. hydro=.true. poisson=.true. pic=.false. cooling=.false. rt=.false. sink=.false. use_fftw=.true. abort_on_mg_nonconvergence=.true.;do
         grep -Fxq " $field" effective.nml
     done
     srun --mpi=pmi2 --cpu-bind=cores "$out/ramses_final3d" effective.nml > run.log 2>&1
     grep -Fq 'Run completed' run.log
     if grep -Eiq 'failed to converge|FATAL:|ERROR:|MPI_ABORT|NaN/Inf detected' run.log;then exit 1;fi
     test -z "$(find . -maxdepth 1 -type d \( -name 'output_*' -o -name 'backup_*' \) -print -quit)")
done
"${python[@]}" check > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum summary.json output_policy.txt job.sbatch revision.txt inputs.sha256 > artifacts.sha256
echo G434_TRANSPORT_PROBE_VERIFIED > COMPLETE
