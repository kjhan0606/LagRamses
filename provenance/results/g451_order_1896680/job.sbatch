#!/bin/bash
#SBATCH --job-name=rar-g451-order
#SBATCH --partition=normal
#SBATCH --ntasks=3
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=5G
#SBATCH --time=00:18:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_order_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_order_%j.err
set -Eeuo pipefail
umask 077
module purge
ulimit -c 0
unset PYTHONPATH PYTHONHOME LD_LIBRARY_PATH PYTHONOPTIMIZE
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ && $SLURM_NTASKS == 3 ]]
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g451_order.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
out=$base/analysis/g451_order_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
echo "$rev" >revision.txt
cp "$0" job.sbatch
show g451_order.py >g451_order.py
cat >parents.sha256 <<EOF
9d1f04669139202cd62736accb29b35b30f727acfad066643ce0d1578e396353  $base/analysis/g451_repack_1896246/artifacts.sha256
d3437764de4a9ca34b2a4217c7808a585eb32b267e5afc78ffe486d08bb86209  $base/analysis/g451_repack_1896533/artifacts.sha256
624560be32a991d64e10c4cd603d7a58e6acec856576a5005954847a36f61aaf  $base/analysis/g451_repack_1895711/artifacts.sha256
48389eb736bb761c5aed0e01fb45f75a4ca4cf43296ecb6f09c05b829f79b561  $base/analysis/g451_repack_1896534/artifacts.sha256
43c7570fca6cf6fe8b474e2d8c495a278915cbe7049d74b4239b9766bb7d89a8  $base/analysis/g451_migrate_1896632/artifacts.sha256
EOF
sha256sum --strict --status -c parents.sha256
mkdir l3 q3 q4
for name in l3 q3 q4;do
    case $name in
        l3) run=g451_extend_l_1804770;packs=(repack_1896246 repack_1896533);;
        q3) run=g451_extend_q_1804769;packs=(repack_1895711 repack_1896534);;
        q4) run=g451_step621_q_1804835;packs=(migrate_1896632);;
    esac
    src=$base/runs/$run
    (cd "$src";test -f COMPLETE;sha256sum --strict --status -c artifacts.sha256)
    sha256sum "$src"/{summary.json,artifacts.sha256} >>parents.sha256
    ln -s "$src/output_0000${name:1}" "$name/original"
    cp "$src/summary.json" "$name/"
    for pack in "${packs[@]}";do
        d=$base/analysis/g451_$pack
        test -f "$d/COMPLETE" && test ! -e "$d/FAILED" || exit 1
        test "$name/original" -ef "$d/original"
        ln -s "$d" "$name/pack_${pack##*_}"
    done
done
echo "Read existing checkpoints without evolving the gas. No new snapshots or backups." >policy.txt
sha256sum revision.txt job.sbatch policy.txt parents.sha256 g451_order.py {l3,q3,q4}/summary.json >inputs.sha256
srun --kill-on-bad-exit=1 --cpu-bind=cores --output=task_%t.log --error=task_%t.log bash -c '
    set -euo pipefail
    names=(l3 q3 q4)
    name=${names[$SLURM_PROCID]}
    for p in "$name"/pack_*;do (cd "$p";sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256 parents.sha256);done
    /home/kjhan/miniconda3/bin/python -IsB g451_order.py "$name"
'
sha256sum --strict --status -c inputs.sha256 parents.sha256
sha256sum revision.txt job.sbatch policy.txt inputs.sha256 parents.sha256 {l3,q3,q4}/{summary,order}.json task_*.log >artifacts.sha256
echo G451_MOMENTUM_SUM_VERIFIED >COMPLETE
