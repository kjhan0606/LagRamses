#!/bin/bash
#SBATCH --job-name=rar-ic-tier
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=00:30:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_tier_ic_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_tier_ic_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
unset PYTHONOPTIMIZE LD_LIBRARY_PATH PYTHONPATH
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/peak_tier_ic.sbatch)
mode=$2
builtin=$base/builds/peak_tier_build_$3
music=$builtin/build/MUSIC
reference=$base/initial_conditions/qumond_g434_zoom_ic_1762920/build/MUSIC
case "$mode" in
trial) targets=(old base tier q); budget=4294967296 ;;
pilot) targets=(q l); budget=34359738368 ;;
*) exit 2 ;;
esac
out=$base/initial_conditions/peak_tier_ic_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
free=$(df -B1 --output=avail .|tail -1)
test "$free" -gt $((2*budget))
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "z=99 $mode paired initial fields only, budget=$budget free=$free. No simulation dumps or backups." >policy.txt
show peak_tier_plan_2026-12-21.md >plan.md
show tools/peak_tier_ic.py >task.py
for f in peak_reference_zoom lcdm_g434_trace_density;do show tools/$f.py >"$f.py";done
(cd "$builtin";test ! -e FAILED
 grep -Fxq TIER_BUILD_VERIFIED COMPLETE
 cmp artifacts.sha256 <(show "results/peak_tier_build_$3/artifacts.sha256")
 sha256sum --strict --status -c artifacts.sha256 products.sha256)
cp "$builtin/music_revision.txt" .
echo "841e891a916df55b1bec52d1ac3789f7384288bb23987185d7a665089052819f  $reference" | sha256sum --strict --status -c -
ln -s "$base/initial_conditions/peak_r2_zoom_1799475" wide
ln -s "$base/initial_conditions/peak_reference_ic_1781020" parent
cmp wide/artifacts.sha256 <(show results/peak_r2_zoom_1799475/artifacts.sha256)
(cd wide;grep -Fxq PAIRED_R2_L11_GENERATED COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
if [[ $mode == pilot ]];then
    proof=$base/initial_conditions/peak_tier_ic_$4
    (cd "$proof"
     grep -Fxq 'TIER_VERIFIED trial' COMPLETE
     cmp artifacts.sha256 <(show "results/peak_tier_ic_$4/artifacts.sha256")
     sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
    cmp task.py "$proof/task.py"
    cmp music_revision.txt "$proof/music_revision.txt"
fi
py=/home/kjhan/miniconda3/bin/python
"$py" -sB task.py prepare "$mode"
sha256sum job.sbatch revision.txt music_revision.txt policy.txt plan.md *.py [boqtl]*/work/music.conf {q,wide/l}/transfer_z99.dat parent/wnoise_0008.bin "$reference" "$music" >inputs.sha256
export I_MPI_FABRICS=shm:ofi I_MPI_OFI_PROVIDER=tcp I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export PATH=/opt/ohpc/pub/intel/oneapi-2025.03/mpi/2021.17/bin:/home/kjhan/miniconda3/bin:$PATH
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:/home/kjhan/miniconda3/lib:${LD_LIBRARY_PATH:-}
export OMP_THREAD_LIMIT=1 OMP_DYNAMIC=FALSE
for k in "${targets[@]}";do
    binary=$music
    if [[ $k == old ]];then binary=$reference;fi
    (cd "$k/work";srun --mpi=pmi2 "$binary" music.conf > ../music.log 2>&1)
    grep -Fq 'Input transfer table covers the nonzero Fourier modes' "$k/work/music.conf_log.txt"
    grep -Fq 'Done!' "$k/music.log"
    sha256sum "$k"/{music.log,work/music.conf_log.txt,work/wnoise_*.bin,ics/level_*/ic_*} >>products.sha256
done
unset LD_LIBRARY_PATH
"$py" -sB task.py check "$mode" >summary.json
sha256sum --strict --status -c inputs.sha256
stat -c %s -- [boqtl]*/ics/level_*/ic_* [boqtl]*/work/wnoise_*.bin |awk '{s+=$1}END{printf "%.0f\n",s}' >storage_bytes.txt
test "$(cat storage_bytes.txt)" -lt "$budget"
sha256sum job.sbatch revision.txt music_revision.txt policy.txt plan.md inputs.sha256 products.sha256 storage_bytes.txt summary.json [boqtl]*/work/music.conf >artifacts.sha256
echo "TIER_VERIFIED $mode" >COMPLETE
