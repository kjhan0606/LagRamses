#!/bin/bash
#SBATCH --job-name=rar-iv-project
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=2G
#SBATCH --nice=1000
#SBATCH --no-requeue
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/iv_project_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/iv_project_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
ulimit -s unlimited
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
[[ $rev =~ ^[a-f0-9]{40}$ ]]
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/iv_project.sbatch")
shift
test "$#" -eq 0
out=$base/analysis/iv_project_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "Pressureless trajectories in fixed DDO 154 fields. No hydrodynamic simulation, snapshots or backups." >policy.txt
show(){ git -C "$repo" show "$rev:provenance/$1"; }
show tools/iv_project.py >iv_project.py
show tools/peak_ddo154_rings.py >peak_ddo154_rings.py
show results/ddo154_force_grid_1753354/ring_fields.json >rings.json
for t in iv_harmonics peak_ddo154_trace peak_ddo154_los peak_ddo154_split disc_linear_response;do
    show "tools/$t.py" >"$t.py"
done
for run in peak_ddo154_trace_1793839:trajectories.json peak_ddo154_los_1793825:response.json iv_offset_1895410:offset.csv;do
    file=${run#*:}
    show "results/${run%:*}/$file" >"$file"
    show "results/${run%:*}/artifacts.sha256" | awk -v f="$file" '$2==f'|sha256sum --strict --status -c -
done
src=$base/analysis/peak_ddo154_tide_1792490
grep -Fxq DDO154_STATIC_FIELDS_SOLVED "$src/COMPLETE"
cmp "$src/artifacts.sha256" <(show results/peak_ddo154_tide_1792490/artifacts.sha256)
(cd "$src"; test ! -e FAILED; sha256sum --strict --status -c artifacts.sha256 planes.sha256)
sha256sum "$src"/{artifacts.sha256,planes.sha256} >parents.sha256
sha256sum job.sbatch *.txt *.py *.csv *.json parents.sha256 >inputs.sha256
module purge
unset PYTHONHOME PYTHONPATH PYTHONOPTIMIZE LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -sB iv_project.py "$src" >progress.txt
sha256sum --strict --status -c inputs.sha256 parents.sha256
sha256sum job.sbatch policy.txt revision.txt parents.sha256 inputs.sha256 signed.csv progress.txt rings.csv views.csv result.json >artifacts.sha256
echo IV_PROJECT_VERIFIED >COMPLETE
