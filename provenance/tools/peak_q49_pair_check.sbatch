#!/bin/bash
#SBATCH --job-name=rar-q49-pair-check
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=2G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_q49_pair_check_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_q49_pair_check_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
out=$base/analysis/peak_q49_pair_check_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
cmp job.sbatch <(git -C "$repo" show "$rev:provenance/tools/peak_q49_pair_check.sbatch")
for file in peak_z49_chain.py peak_q320_route.py peak_z49_leg.py peak_zoom_l49.sbatch; do
 git -C "$repo" show "$rev:provenance/tools/$file" >"$file"
done
bash -n peak_zoom_l49.sbatch
src=$base/runs/peak_qpp_lsegment_1797593
sed -e 's/^  nstepmax=320$/  nstepmax=621/' -e 's/^  aout=.*/  aout=0.02000715729523397/' "$src/effective.nml" >candidate.nml
echo 'ef6e9c985fca7161b85f8d939120ff5a35b1eab852898e115a7fe01215e2bb5c  candidate.nml' | sha256sum --strict --status -c -
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE
srun /home/kjhan/miniconda3/bin/python -sB peak_z49_chain.py preflight q_PP >summary.json
sha256sum "$src"/{effective.nml,revision.txt,AUDITED} "$base"/runs/peak_z49_leg_180388{6,7,8,9}/approved.sha256 >inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 *.py peak_zoom_l49.sbatch candidate.nml summary.json >artifacts.sha256
echo Q49_PAIR_ROUTE_CHECKED >COMPLETE
