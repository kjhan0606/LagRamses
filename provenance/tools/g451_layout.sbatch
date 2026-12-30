#!/bin/bash
#SBATCH --job-name=rar-g451-layout
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=00:12:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_layout_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_layout_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:$1"; }
cmp "$0" <(show provenance/tools/g451_layout.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
out=$base/analysis/g451_layout_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
module purge
unset PYTHONPATH PYTHONOPTIMIZE PYTHONHOME LD_LIBRARY_PATH
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
free=$(df -B1 --output=avail .|tail -1)
test "$free" -gt 10485760
echo "Read-only G451 layout replay. No evolution, restart copies, dumps or backups. 10 MiB budget. $free bytes free." >policy.txt
for key in g451_layout.py g451_repack.py g451_hilbert.py;do show "provenance/tools/$key" >"$key";done
show patch/cuRamses/hilbert.f90 >hilbert.f90
cmp hilbert.f90 <(git -C "$repo" show 057190887c8c7136747de8c7921b309fee187268:patch/cuRamses/hilbert.f90)
for spec in q:1804769:1895711 l:1804770:1895712;do
    IFS=: read -r m src pack <<<"$spec"
    ref=$base/runs/g451_extend_${m}_$src
    grep -Fxq "G451_EXTENDED_VERIFIED $m" "$ref/COMPLETE"
    show "provenance/results/g451_repack_$pack/parents.sha256" >>parents.sha256
    show "provenance/results/g451_repack_$pack/layout.json" >"$pack.json"
    cmp "$pack.json" "$base/analysis/g451_repack_$pack/layout.json"
    ln -s "$ref/output_00003/data_00003.h5" "$m.h5"
done
sha256sum --strict --status -c parents.sha256
for ref in "$base"/runs/{g451_extend_q_1804769,g451_extend_l_1804770};do
    (cd "$ref";sha256sum --strict --status -c checkpoint.sha256 artifacts.sha256)
done
sha256sum revision.txt job.sbatch *.py hilbert.f90 189571{1,2}.json parents.sha256 policy.txt >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB g451_layout.py >checks.txt
sha256sum --strict --status -c inputs.sha256 parents.sha256
sha256sum revision.txt job.sbatch parents.sha256 inputs.sha256 policy.txt capacities.json checks.txt >artifacts.sha256
echo G451_LAYOUT_REPLAY_VERIFIED >COMPLETE
