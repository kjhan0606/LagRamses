#!/bin/bash
#SBATCH --job-name=rar-ic-ellipsoid
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=64G
#SBATCH --time=01:30:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_ellipsoid_ic_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_ellipsoid_ic_%j.err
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
cmp "$0" <(show tools/peak_ellipsoid_ic.sbatch)
mode=ellipsoid
builtin=$base/builds/peak_tier_build_1799973
music=$builtin/build/MUSIC
reference=$base/initial_conditions/qumond_g434_zoom_ic_1762920/build/MUSIC
targets=(q l)
budget=$((80*1024**3))
out=$base/initial_conditions/peak_ellipsoid_ic_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >"$out/FAILED"' ERR
free=$(df -B1 --output=avail .|tail -1)
test "$free" -gt $((2*budget))
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "z=99 $mode paired initial fields only, budget=$budget free=$free. No simulation dumps or backups." >policy.txt
show peak_tier_source_2026-12-21.md >plan.md
show tools/peak_ellipsoid_ic.py >task.py
show tools/peak_tier_ic.py >peak_tier_ic.py
show results/peak_tier_source_1800306/summary.json >design.json
for f in peak_reference_zoom lcdm_g434_trace_density;do show tools/$f.py >"$f.py";done
(cd "$builtin";test ! -e FAILED
 grep -Fxq TIER_BUILD_VERIFIED COMPLETE
 cmp artifacts.sha256 <(show "results/peak_tier_build_1799973/artifacts.sha256")
 sha256sum --strict --status -c artifacts.sha256 products.sha256)
cp "$builtin/music_revision.txt" .
echo "841e891a916df55b1bec52d1ac3789f7384288bb23987185d7a665089052819f  $reference" | sha256sum --strict --status -c -
ln -s "$base/initial_conditions/peak_r2_zoom_1799475" wide
ln -s "$base/initial_conditions/peak_reference_ic_1781020" parent
cmp wide/artifacts.sha256 <(show results/peak_r2_zoom_1799475/artifacts.sha256)
(cd wide;grep -Fxq PAIRED_R2_L11_GENERATED COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
ln -s "$base/initial_conditions/peak_tier_ic_1800013" original
cmp original/artifacts.sha256 <(show results/peak_tier_ic_1800013/artifacts.sha256)
cmp peak_tier_ic.py original/task.py
cmp music_revision.txt original/music_revision.txt
(cd original;test ! -e FAILED;grep -Fxq "TIER_VERIFIED pilot" COMPLETE
 sha256sum --strict --status -c artifacts.sha256)
cmp design.json "$base/analysis/peak_tier_source_1800306/summary.json"
py=/home/kjhan/miniconda3/bin/python
"$py" -sB task.py prepare "$mode"
sha256sum job.sbatch revision.txt music_revision.txt policy.txt plan.md design.json *.py [ql]/work/music.conf {q,wide/l}/transfer_z99.dat parent/wnoise_0008.bin "$reference" "$music" >inputs.sha256
export I_MPI_FABRICS=shm:ofi I_MPI_OFI_PROVIDER=tcp I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export PATH=/opt/ohpc/pub/intel/oneapi-2025.03/mpi/2021.17/bin:/home/kjhan/miniconda3/bin:$PATH
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:/home/kjhan/miniconda3/lib:${LD_LIBRARY_PATH:-}
export OMP_THREAD_LIMIT=1 OMP_DYNAMIC=FALSE
for k in "${targets[@]}";do
    binary=$music
    (cd "$k/work";srun --mpi=pmi2 "$binary" music.conf > ../music.log 2>&1)
    grep -Fq 'Input transfer table covers the nonzero Fourier modes' "$k/work/music.conf_log.txt"
    grep -Fq 'Done!' "$k/music.log"
    sha256sum "$k"/{music.log,work/music.conf_log.txt,work/wnoise_*.bin,ics/level_*/ic_*} >>products.sha256
done
unset LD_LIBRARY_PATH
"$py" -sB task.py check "$mode" >summary.json
sha256sum --strict --status -c inputs.sha256
stat -c %s -- [ql]/ics/level_*/ic_* [ql]/work/wnoise_*.bin |awk '{s+=$1}END{printf "%.0f\n",s}' >storage_bytes.txt
test "$(cat storage_bytes.txt)" -lt "$budget"
sha256sum job.sbatch revision.txt music_revision.txt policy.txt plan.md inputs.sha256 products.sha256 storage_bytes.txt summary.json [ql]/work/music.conf >artifacts.sha256
echo "TIER_VERIFIED $mode" >COMPLETE
