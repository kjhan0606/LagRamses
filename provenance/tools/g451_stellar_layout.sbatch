#!/bin/bash
#SBATCH --job-name=rar-g451-star-layout
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=00:12:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_star_layout_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_star_layout_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:$1"; }
cmp "$0" <(show provenance/tools/g451_stellar_layout.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
out=$base/analysis/g451_star_layout_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
module purge
unset PYTHONPATH PYTHONOPTIMIZE PYTHONHOME LD_LIBRARY_PATH
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
free=$(df -B1 --output=avail .|tail -1)
test "$free" -gt 1073741824
echo "Repartition two synthetic stellar checkpoints, one copy each (~85 MiB combined). Replay the original G451 layouts read-only. No RAMSES run or new physical epoch. $free bytes free." >policy.txt
for key in g451_layout.py g451_repack.py g451_hilbert.py;do show "provenance/tools/$key" >"$key";done
show patch/cuRamses/hilbert.f90 >hilbert.f90
prev=$base/analysis/g451_layout_1895964
grep -Fxq G451_LAYOUT_REPLAY_VERIFIED "$prev/COMPLETE"
(cd "$prev";sha256sum --strict --status -c artifacts.sha256 inputs.sha256 parents.sha256)
cmp hilbert.f90 "$prev/hilbert.f90"
cmp g451_layout.py "$prev/g451_layout.py"
cmp g451_hilbert.py "$prev/g451_hilbert.py"
cmp "$prev/capacities.json" <(show provenance/results/g451_layout_1895964/capacities.json)
cp "$prev"/189571{1,2}.json .
srcq=$base/runs/peak_qmpi_1791735
srcl=$base/runs/peak_l_p3r_AddKbgNh
cat >parents.sha256 <<EOF
28ed964b9374fd81ac0f594a928c5bc2e9e47a4151fa2155015283ee792da55f  $srcq/artifacts.sha256
437b6a0481924db41b157cf7f87a60b2c6db4383ea86b2917b0744b9da88ba4d  $srcq/continuous/output_00001/data_00001.h5
4b1ded05a6a433b248b09d32785adb07d5b9fa58f47b4e3190569f5fc243ad1e  $srcl/artifacts.sha256
0525ae3d08493f4c1522d73470a5013429b5145909007f731d0763fa65e1c630  $srcl/continuous/output_00001/data_00001.h5
EOF
cat "$prev/parents.sha256" >>parents.sha256
sha256sum --strict --status -c parents.sha256
sha256sum revision.txt job.sbatch *.py hilbert.f90 189571{1,2}.json policy.txt parents.sha256 >inputs.sha256
for m in q l;do
    src=$srcq; ranks=8
    if [[ $m == l ]]; then src=$srcl; ranks=16;fi
    (cd "$src";sha256sum --strict --status -c artifacts.sha256 inputs.sha256 logs.sha256)
    mkdir "$m"
    ln -s "$src/continuous/output_00001" "$m/original"
    ln -s ../hilbert.f90 "$m/hilbert.f90"
    (cd "$m";/home/kjhan/miniconda3/bin/python -sB ../g451_repack.py "$m" "$ranks" --stellar-control |tee checks.txt)
    sha256sum "$m"/output_00001/{COMPLETE,data_00001.h5,info_00001.txt} >>checkpoint.sha256
    ln -s "$(readlink -e "$prev/$m.h5")" "$m.h5"
    (cd "$(dirname "$(readlink -e "$m.h5")")/..";sha256sum --strict --status -c checkpoint.sha256 artifacts.sha256)
done
/home/kjhan/miniconda3/bin/python -sB g451_layout.py >checks.txt
cmp capacities.json "$prev/capacities.json"
sha256sum --strict --status -c inputs.sha256 parents.sha256 checkpoint.sha256
sha256sum revision.txt job.sbatch parents.sha256 inputs.sha256 policy.txt capacities.json checks.txt \
    ?/{layout.json,fields.json,checks.txt} checkpoint.sha256 >artifacts.sha256
echo G451_STAR_LAYOUT_VERIFIED >COMPLETE
