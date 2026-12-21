#!/bin/bash
#SBATCH --partition=normal
#SBATCH --ntasks=8
#SBATCH --job-name=rar-idmap
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=32G
#SBATCH --time=00:30:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_idmap_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_idmap_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
out=$2
[[ "$out" =~ ^/gpfs/kjhan/RAR_QUMOND/runs/peak_idmap_[a-zA-Z0-9]{8}$ ]]
[[ $rev =~ ^[a-f0-9]{40}$ && $SLURM_NTASKS == 8 ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/peak_idmap.sbatch)
gate=$base/runs/peak_lwide_gate_40ZP9B19
parent=$base/runs/peak_lwide_parent9_FCvRhcx3
cd "$out"
[[ $(pwd -P) == "$out" ]]
mkdir claimed
trap 'echo "$LINENO" >FAILED' ERR
free=$(df -B1 --output=avail .|tail -1)
test "$free" -gt 21474836480
(cd "$gate"
 grep -Fxq 1798797 jobid.txt
 grep -Fxq LCDM_WIDE_GATE_VERIFIED COMPLETE
 cmp artifacts.sha256 <(show results/peak_lwide_gate_1798797/artifacts.sha256)
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256 logs.sha256)
grep -Fxq 1798809 "$parent/jobid.txt"
cmp "$gate/ramses_final3d" "$parent/ramses_final3d"
sha256sum --strict --status -c staged.sha256
echo '163385ce44379a4f06db5e76ee445c17865677aa09d90f5bf1aacfbdf836946e  effective.nml' |sha256sum -c -
sed 's/^ aout=1.1$/ aout=0.009999999776482582/' "$gate/effective.nml"|cmp - effective.nml
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "$SLURM_JOB_ID" >jobid.txt
cp "$gate"/{ramses_final3d,executable_revisions.txt} .
ln -s "$gate"/{ic8,ssp} .
for f in ic8/ic_* ssp/*;do test "$f" -ef "$parent/$f";done
test ! -e ic8/ic_particle_ids
echo "$out/effective.nml L8 initial CDM identity snapshot only. nstepmax=2 noutput=1 aout=0.009999999776482582 tout=1e100 foutput=fbackup=1e9 ~5.2GiB budget=10GiB free=$free" >output_policy.txt
sha256sum job.sbatch jobid.txt revision.txt effective.nml staged.sha256 executable_revisions.txt ramses_final3d output_policy.txt ic8/ic_* ssp/* "$gate/artifacts.sha256" >inputs.sha256
cmp <(grep -E '  (ic8/|ssp/|ramses_final3d$)' inputs.sha256|sort) <(grep -E '  (ic8/|ssp/|ramses_final3d$)' "$parent/inputs.sha256"|sort)
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE I_MPI_FABRICS=shm:ofi I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
while IFS= read -r key; do unset "$key"; done < <(compgen -e RAR_ || true)
    export RAR_GLOBAL_INVENTORY=1 RAR_COOLING_FRW_INTEGRAL=1 RAR_COOLING_LEVEL_SUMMARY=1

export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$out/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$out/ssp/snia_effective_ssp_runtime.nml"
TIMEFORMAT='elapsed_seconds=%R'
{ time srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --output=rank_%t.log --error=rank_%t.log \
    ./ramses_final3d effective.nml </dev/null; } > launcher.log 2> timing.txt
grep -Fq 'IC/namelist omega_b consistent:' rank_0.log
grep -Fq 'FFTW3 CPU direct Poisson solver enabled' rank_0.log
grep -Fq 'Run completed' rank_0.log
for f in rank_*.log; do
    if grep -Eqi 'FATAL:|failed to converge|did not converge|ERROR:|NaN/Inf detected|MPI_ABORT|godunov[+]sync lev=' "$f"; then exit 1; fi
done
shopt -s nullglob
outputs=(output_[0-9]*)
backups=(backup_*)
test "${#backups[@]}" = 0
test "${#outputs[@]}" = 1
test -f output_00001/COMPLETE
unset LD_LIBRARY_PATH PYTHONOPTIMIZE PYTHONPATH
/home/kjhan/miniconda3/bin/python -IsB - <<'PY' >summary.json
import json, h5py, numpy as np, pathlib
p=pathlib.Path("output_00001/data_00001.h5")
assert 0<p.stat().st_size<10*1024**3
with h5py.File(p) as h:
    get=lambda k: np.asarray(h["header"].attrs[k]).item()
    assert get("nstep_coarse")==0
    np.testing.assert_allclose(get("aexp"), float(np.float32(.01)), rtol=1.e-12, atol=0)
    assert len(h["particles/identity"])==256**3
    print(json.dumps(dict(step=0, a=get("aexp"), particles=256**3, bytes=p.stat().st_size),indent=2))
PY
sha256sum --strict --status -c inputs.sha256
sha256sum rank_*.log output_00001/* >full.sha256
sha256sum job.sbatch jobid.txt revision.txt effective.nml staged.sha256 executable_revisions.txt output_policy.txt inputs.sha256 timing.txt full.sha256 summary.json >artifacts.sha256
echo INITIAL_CDM_WRITTEN >COMPLETE
