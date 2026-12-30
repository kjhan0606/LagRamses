#!/bin/bash
#SBATCH --job-name=rar-g451-star-read
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_star_read_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_star_read_%j.err
# The first comparison included ncpu in the equality check. Reanalyse its two complete dumps.
set -Eeuo pipefail
umask 077
ulimit -c 0
module purge
unset PYTHONPATH PYTHONOPTIMIZE PYTHONHOME LD_LIBRARY_PATH
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
src=/gpfs/kjhan/RAR_QUMOND/runs/g451_star_ranks_l_hhqr9Dtz
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:$1"; }
cmp "$0" <(show provenance/tools/g451_star_read.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
out=$base/analysis/g451_star_read_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
grep -Fxq 1896438 "$src/claimed/jobid"
grep -Fxq 9288521f0c9f0c018e2bbf8fb197c84b5ccebed5 "$src/revision.txt"
cat >parents.sha256 <<EOF
5dac8547141dd3d5384d552d552f5eae1aa41d6da65df4c5011f85d1fcebd454  $src/parents.sha256
fa6a8fdee435e2c6b3cb1ee95d16b56d6eba78076036cb26d354e7ee5d937e8f  $src/inputs.sha256
f0eef9df30c81b71a68ffb3805f94800020f92841abc4536ff07195986099d71  $src/raw.sha256
e62dae26ab51be410e715a4a28ef09320b6c32a2d735ad0f80b2a7e2294281fb  $src/logs.sha256
EOF
verify(){
  sha256sum --strict --status -c parents.sha256
  (cd "$src";sha256sum --strict --status -c inputs.sha256 parents.sha256 raw.sha256 logs.sha256)
}
verify
for arm in reference doubled;do
    grep -Fq 'Run completed' "$src/$arm/rank_0.log"
    grep -Fxq 00002 "$src/$arm/output_00002/COMPLETE"
    test -s "$src/$arm/agn_coarse_state_v1.jsonl"
    ln -s "$src/$arm" "$arm"
    sha256sum "$src/$arm/agn_coarse_state_v1.jsonl" >>parents.sha256
done
for key in g451_stellar_ranks.py g451_repack.py g451_hilbert.py; do show "provenance/tools/$key" >"$key"; done
show patch/cuRamses/hilbert.f90 >hilbert.f90
sha256sum job.sbatch revision.txt parents.sha256 *.py hilbert.f90 >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB g451_stellar_ranks.py l >comparison.json
verify
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 parents.sha256 comparison.json \
    {reference,doubled}/{effective.nml,agn_coarse_state_v1.jsonl} >artifacts.sha256
echo G451_STELLAR_RANKS_MEASURED_l >COMPLETE
