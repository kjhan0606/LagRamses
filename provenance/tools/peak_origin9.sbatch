#!/bin/bash
#SBATCH --partition=normal
#SBATCH --ntasks=16
#SBATCH --job-name=rar-origin9-q
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=16G
#SBATCH --time=18:00:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_origin9_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_origin9_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
branch=$2
out=$3
dt=0.0425
[[ $rev =~ ^[0-9a-f]{40}$ && $out =~ ^/gpfs/kjhan/RAR_QUMOND/runs/peak_origin9_${branch}_[a-zA-Z0-9]{8}$ ]]
test "$(realpath "$out")" = "$out"
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/peak_origin9.sbatch)
case "$branch" in
q) test "$SLURM_NTASKS" = 16
   ref=$base/runs/peak_z9_wide_parent9_82MvtRxJ
   gate=/gpfs/kjhan/RAR_QUMOND/runs/peak_tag9_q_SPVcu8Qf
   size=3.4; target=0.1 ;;
l) test "$SLURM_NTASKS" = 8
   ref=/gpfs/kjhan/RAR_QUMOND/runs/peak_lwide_parent9_FCvRhcx3
   gate=/gpfs/kjhan/RAR_QUMOND/runs/peak_tag9_l_ZtGjSYj6
   size=5.2; target=0.10003091600664463 ;;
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
test "$free" -gt 21474836480
ln -s "$ref" reference
check=$base/analysis/peak_tag9_check_1798041
(cd "$check"
 grep -Fxq TAG9_CHECK_VERIFIED COMPLETE
 cmp artifacts.sha256 <(show results/peak_tag9_check_1798041/artifacts.sha256)
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
if [[ $branch == q ]];then
 test "$gate" -ef "$check/q"
 parent_rev=26dbffe2848686cdc0557f095e95118d4e11593f
else
 parent_rev=6601b4aafa118d77449c9a7a6eff9d07590015bd
 (cd "$gate"
  grep -Fxq 1798849 jobid.txt
  grep -Fxq f5cca07840679ec27160a8cb3d1ff13bf50d2896 revision.txt
  grep -Fxq 'Z9_TAG_GATE_VERIFIED l' COMPLETE
  test ! -e FAILED
  cmp artifacts.sha256 <(show results/peak_tag9_l_1798849/artifacts.sha256)
  sha256sum --strict --status -c inputs.sha256 artifacts.sha256 logs.sha256)
 cmp "$gate/origin.json" "$check/l/origin.json"
 cmp "$gate/ic8/ic_pvar_00013" "$check/l/ic8/ic_pvar_00013"
fi
(cd reference
 grep -Fxq "$parent_rev" revision.txt
 grep -Fxq "PARENT_Z9_VERIFIED $branch" COMPLETE
 test ! -e FAILED
 if [[ $branch == q ]];then
   cmp artifacts.sha256 <(show results/peak_z9_wide_1795165/artifacts.sha256)
   sha256sum --strict --status -c logs.sha256
 else
   grep -Fxq "1798809 $parent_rev l parent9" AUDITED
   grep -Fxq 1798809 jobid.txt
   sha256sum --strict --status -c logs.sha256
   cmp job.sbatch <(git -C "$repo" show "$parent_rev:provenance/tools/peak_lwide.sbatch")
   cmp q_parent.sha256 <(show results/peak_z9_wide_1795165/artifacts.sha256)
 fi
 sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
sector=${4:-sphere}
if [[ $sector != sphere ]];then
 test "$branch" = q
 case "$sector" in +x|-x|+y|-y|+z|-z|r24) ;; *) exit 2;; esac
 gate=${5:?Supply verified sector gate directory}
 [[ $gate =~ ^/gpfs/kjhan/RAR_QUMOND/runs/peak_tag9_q_[a-zA-Z0-9]{8}$ ]]
 (cd "$gate"
  if [[ $sector == r24 ]];then
   grep -Fxq 'Z9_RADIAL_GATE_VERIFIED q r24' COMPLETE
   cmp task.py <(show tools/peak_tag9.py)
  else
   grep -Fxq "Z9_SECTOR_GATE_VERIFIED q $sector" COMPLETE
   cmp sector.py <(show tools/peak_initial_sector.py)
  fi
  test ! -e FAILED
  cmp job.sbatch <(git -C "$repo" show "$(cat revision.txt):provenance/tools/peak_tag9.sbatch")
  sha256sum --strict --status -c artifacts.sha256 inputs.sha256 logs.sha256)
fi
cmp "$gate/ramses_final3d" reference/ramses_final3d
for key in nrestart=0 noutput=1 tout=1.0d100 "aout=$target" foutput=1000000000 fbackup=1000000000 hydro=.true. metal=.true. cooling=.true. pic=.true. cosmo=.true. poisson=.true. sink=.false. rt=.false. abort_on_mg_nonconvergence=.true. dust_mass_enabled=.false.;do
 grep -Fxq "$key" <(sed 's/^[ ]*//' effective.nml)
done
echo "$out/effective.nml branch=$branch z99 -> z9. 10 GiB budget including tag and one $size GiB snapshot. Free $free bytes. noutput=1 aout=$target tout=1e100 foutput=fbackup=1e9. Zero backups." >policy.txt
mkdir ic8
ln -s "$ref"/ic8/ic_* ic8/
test ! -e ic8/ic_pvar_00013
ln -s "$ref"/{ssp,tests,provenance} .
cp "$ref"/{ramses_final3d,peak_parent_epoch.py,selection.json} .
show tools/peak_tag9.py >tag.py
show tools/peak_origin9.py >task.py
show results/peak_z9_supply_1797755/summary.json >supply.json
py=/home/kjhan/miniconda3/bin/python
if [[ $sector == sphere ]];then
 env -u LD_LIBRARY_PATH -u PYTHONPATH OPENBLAS_NUM_THREADS=1 "$py" -IsB tag.py "$branch" prepare >origin.json
elif [[ $sector == r24 ]];then
 env -u LD_LIBRARY_PATH -u PYTHONPATH OPENBLAS_NUM_THREADS=1 "$py" -IsB tag.py "$branch" prepare 24 >origin.json
 echo 'Cumulative initial sphere, radius 24 parent cells.' >>policy.txt
else
 show tools/peak_initial_sector.py >sector.py
 show results/peak_origin9_q_1798055/origin.json >sphere.json
 env -u LD_LIBRARY_PATH -u PYTHONPATH OPENBLAS_NUM_THREADS=1 "$py" -IsB sector.py "$sector" >origin.json
 printf 'Exterior sector %s, same gravity and physics as the verified spherical parent.\n' "$sector" >> policy.txt
fi
cmp origin.json "$gate/origin.json"
cmp ic8/ic_pvar_00013 "$gate/ic8/ic_pvar_00013"
if [[ $branch == q ]];then
 cp "$ref/audit.py" .
else
 cmp "$ref/peak_lwide.py" "$gate/peak_lwide.py"
 cp "$ref/peak_lwide.py" .
 sed 's/any(r\[11:21\])/any(r[11:20])/' "$ref/provenance/tools/peak_parent_lstep.py" >check.py
 grep -Fq 'any(r[11:20])' check.py
fi
sha256sum job.sbatch revision.txt effective.nml policy.txt staged.sha256 *.py *.json ic8/ic_* ramses_final3d ssp/* reference/artifacts.sha256 "$check/artifacts.sha256" >inputs.sha256
if [[ $branch == l || $sector != sphere ]];then sha256sum "$gate/artifacts.sha256" >>inputs.sha256;fi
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
test "${files[*]}" = output_00001
test -f output_00001/COMPLETE
grep -Fq 'FFTW3 CPU direct Poisson solver enabled' rank_0.log
unset LD_LIBRARY_PATH PYTHONOPTIMIZE
export PYTHONPATH="$out:$out/tests:$out/provenance/tools"
if [[ $branch == q ]];then
 grep -Fq RAR_QUMOND_FFT_PRECOND_V1 rank_0.log
 awk '$1=="RAR_COMPOSITE_MODEL_V1" {n++; if ($2!="T" || $3!=0 || NF!=3) bad=1} END {exit (!n || bad)}' rank_0.log
 "$py" -sB audit.py parent9 wide >transport.json
else
 count=$(grep -c '^PEAK_WORK ' rank_0.log)
 ((count>=360 && count<=511))
 "$py" -IsB peak_lwide.py "$count" reference >precision.json
 "$py" -IsB provenance/tools/peak_limit_check.py "$count" >limit.json
 "$py" -sB check.py "$target" >lcdm_summary.json
fi
"$py" -sB peak_parent_epoch.py "$branch" parent9 >epoch.json
"$py" -sB task.py "$branch" >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum rank_*.log output_00001/{COMPLETE,info_00001.txt,data_00001.h5} >logs.sha256
bytes=$(stat -c %s * ic8/ic_pvar_00013 output_00001/* |awk '{s+=$1}END{print s+0}')
awk -v x="$bytes" 'BEGIN{exit !(x>0 && x<10*1073741824)}'
sha256sum job.sbatch revision.txt jobid.txt policy.txt staged.sha256 effective.nml *.json inputs.sha256 logs.sha256 timing.txt >artifacts.sha256
if [[ $sector == sphere ]];then
 echo "Z9_ORIGIN_VERIFIED $branch" >COMPLETE
elif [[ $sector == r24 ]];then
 echo "Z9_RADIAL_ORIGIN_VERIFIED $branch $sector" >COMPLETE
else
 echo "Z9_SECTOR_ORIGIN_VERIFIED $branch $sector" >COMPLETE
fi
