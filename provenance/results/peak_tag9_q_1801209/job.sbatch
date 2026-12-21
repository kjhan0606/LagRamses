#!/bin/bash
#SBATCH --partition=normal
#SBATCH --ntasks=16
#SBATCH --job-name=rar-tag9-q
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=16G
#SBATCH --time=00:25:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_tag9_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_tag9_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
branch=$2
out=$3
dt=0.0425
[[ $rev =~ ^[0-9a-f]{40}$ && $out =~ ^/gpfs/kjhan/RAR_QUMOND/runs/peak_tag9_${branch}_[a-zA-Z0-9]{8}$ ]]
sector=${4:-sphere}
if [[ $sector != sphere ]]; then
 case "$sector" in +x|-x|+y|-y|+z|-z|r24) ;; *) exit 2;; esac
 test "$branch" = q
fi
test "$(realpath "$out")" = "$out"
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/peak_tag9.sbatch)
case "$branch" in
q) test "$SLURM_NTASKS" = 16
   gate=peak_z9_gate_1795154
   ref=$base/runs/peak_z9_wide_gate_o6vz4oQS
   grep -Fxq Z9_KICK_GATE_VERIFIED "$ref/COMPLETE";;
l) test "$SLURM_NTASKS" = 8
   gate=peak_lwide_gate_1798797
   ref=/gpfs/kjhan/RAR_QUMOND/runs/peak_lwide_gate_40ZP9B19
   grep -Fxq LCDM_WIDE_GATE_VERIFIED "$ref/COMPLETE"
   grep -Fxq 6601b4aafa118d77449c9a7a6eff9d07590015bd "$ref/revision.txt";;
*) exit 2;;
esac
cd "$out"
mkdir claimed
trap 'touch "$out/FAILED"' ERR
echo "$rev" >revision.txt
echo "$SLURM_JOB_ID" >jobid.txt
cp "$0" job.sbatch
sha256sum --strict --status -c staged.sha256
cmp effective.nml "$ref/effective.nml"
free=$(df -B1 --output=avail .|tail -1)
test "$free" -gt 2147483648
ln -s "$ref" reference
(cd reference
 cmp artifacts.sha256 <(show results/$gate/artifacts.sha256)
 sha256sum --strict --status -c inputs.sha256 artifacts.sha256
 sha256sum --strict --status -c logs.sha256)
for key in nstepmax=2 nrestart=0 noutput=1 tout=1.0d100 aout=1.1 foutput=1000000000 fbackup=1000000000 hydro=.true. metal=.true. cooling=.true. pic=.true. cosmo=.true. poisson=.true. sink=.false. rt=.false. abort_on_mg_nonconvergence=.true. dust_mass_enabled=.false.;do
 grep -Fxq "$key" <(sed 's/^[ ]*//' effective.nml)
done
echo "$out/effective.nml branch=$branch z99 two steps. 2 GiB budget including 67 MB tracer file. Free $free bytes. noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1e9. Zero snapshots and backups." >policy.txt
mkdir ic8
ln -s "$ref"/ic8/ic_* ic8/
test ! -e ic8/ic_pvar_00013
ln -s "$ref"/{ssp,tests,provenance} .
cp "$ref/ramses_final3d" .
show tools/peak_tag9.py >task.py
show results/peak_z9_supply_1797755/summary.json >supply.json
py=/home/kjhan/miniconda3/bin/python
if [[ $sector == sphere ]]; then
 env -u LD_LIBRARY_PATH -u PYTHONPATH OPENBLAS_NUM_THREADS=1 "$py" -IsB task.py "$branch" prepare >origin.json
elif [[ $sector == r24 ]];then
 env -u LD_LIBRARY_PATH -u PYTHONPATH OPENBLAS_NUM_THREADS=1 "$py" -IsB task.py "$branch" prepare 24 >origin.json
 echo 'Cumulative initial sphere, radius 24 parent cells.' >>policy.txt
else
 show tools/peak_initial_sector.py >sector.py
 show results/peak_origin9_q_1798055/origin.json >sphere.json
 env -u LD_LIBRARY_PATH -u PYTHONPATH OPENBLAS_NUM_THREADS=1 "$py" -IsB sector.py "$sector" >origin.json
fi
if [[ $branch == q ]];then
 cp "$ref/audit.py" .
else
 # Compare the same tagged gas with the audited, earlier two-step logs.
 prior=$base/analysis/peak_tag9_check_1798041
 (cd "$prior"
  grep -Fxq TAG9_CHECK_VERIFIED COMPLETE
  cmp artifacts.sha256 <(show results/peak_tag9_check_1798041/artifacts.sha256)
  sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
 cmp origin.json "$prior/l/origin.json"
 cmp ic8/ic_pvar_00013 "$prior/l/ic8/ic_pvar_00013"
 cmp "$ref/peak_lwide.py" <(show tools/peak_lwide.py)
 cp "$ref/peak_lwide.py" .
 # Check all previously empty species except the new passive slot.
 sed 's/any(r\[11:21\])/any(r[11:20])/' "$ref/provenance/tools/peak_parent_lstep.py" >check.py
 grep -Fq 'any(r[11:20])' check.py
fi
sha256sum job.sbatch revision.txt effective.nml policy.txt staged.sha256 *.py *.json ic8/ic_* ramses_final3d ssp/* reference/artifacts.sha256 >inputs.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE I_MPI_FABRICS=shm:ofi I_MPI_OFI_PROVIDER=tcp I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
while IFS= read -r key; do unset "$key"; done < <(compgen -e RAR_ || true)
if [[ $branch == q ]];then
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_STELLAR_PIC=1 RAR_QUMOND_STELLAR_SOURCES=1 RAR_NATIVE_PARTICLE_ROLE=baryon
export RAR_GLOBAL_INVENTORY=1
export RAR_QUMOND_FFT_PRECOND=1 RAR_QUMOND_MPI_FFT=1 RAR_QUMOND_EVOLVE_DT="$dt" RAR_COOLING_FRW_INTEGRAL=1
export RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.00390625
else
    export RAR_GLOBAL_INVENTORY=1 RAR_COOLING_FRW_INTEGRAL=1 RAR_COOLING_LEVEL_SUMMARY=1
fi
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$out/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$out/ssp/snia_effective_ssp_runtime.nml"
TIMEFORMAT='elapsed_seconds=%R'
{ time srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --output=rank_%t.log --error=rank_%t.log \
    ./ramses_final3d effective.nml </dev/null; } > launcher.log 2> timing.txt
git -C "$repo" show "$rev:provenance/tools/astra_check_cooling_logs.sh" | bash -s -- . "$SLURM_NTASKS"
for f in rank_*.log; do
    if grep -Eqi 'FATAL:|failed to converge|did not converge|ERROR:|NaN/Inf detected|MPI_ABORT|godunov[+]sync lev=' "$f"; then exit 1; fi
done
shopt -s nullglob
files=(output_* backup_*)
test "${#files[@]}" -eq 0
grep -Fq 'FFTW3 CPU direct Poisson solver enabled' rank_0.log
unset LD_LIBRARY_PATH PYTHONOPTIMIZE
export PYTHONPATH="$out:$out/tests:$out/provenance/tools"
if [[ $branch == q ]];then
 grep -Fq RAR_QUMOND_FFT_PRECOND_V1 rank_0.log
 awk '$1=="RAR_COMPOSITE_MODEL_V1" {n++; if ($2!="T" || $3!=0 || NF!=3) bad=1} END {exit (!n || bad)}' rank_0.log
 "$py" -sB audit.py gate wide >transport.json
else
 "$py" -IsB peak_lwide.py 2 "$prior/l" >precision.json
 "$py" -sB check.py >transport.json
 "$py" -IsB provenance/tools/peak_limit_check.py 2 --startup >limit.json
fi
"$py" -IsB task.py "$branch" audit >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum rank_*.log transport.json >logs.sha256
if [[ $branch == l ]];then sha256sum precision.json limit.json >>logs.sha256;fi
sha256sum job.sbatch revision.txt jobid.txt policy.txt staged.sha256 effective.nml origin.json summary.json inputs.sha256 logs.sha256 timing.txt >artifacts.sha256
if [[ $sector == sphere ]]; then
 echo "Z9_TAG_GATE_VERIFIED $branch" >COMPLETE
elif [[ $sector == r24 ]];then
 echo "Z9_RADIAL_GATE_VERIFIED $branch $sector" >COMPLETE
else
 echo "Z9_SECTOR_GATE_VERIFIED $branch $sector" >COMPLETE
fi
