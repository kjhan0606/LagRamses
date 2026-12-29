#!/bin/bash
#SBATCH --job-name=rar-iv-offset
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=2G
#SBATCH --nice=1000
#SBATCH --no-requeue
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/iv_offset_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/iv_offset_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
ulimit -s unlimited
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
[[ $rev =~ ^[a-f0-9]{40}$ ]]
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/iv_offset.sbatch")
shift
test "$#" -eq 0
out=$base/analysis/iv_offset_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "Read static DDO 154 gravity planes only. No simulation, snapshots or backups. Single-companion experiment" >policy.txt
show(){ git -C "$repo" show "$rev:provenance/$1"; }
show tools/iv_offset.py >iv_offset.py
show tools/peak_ddo154_rings.py >peak_ddo154_rings.py
show results/ddo154_force_grid_1753354/ring_fields.json >rings.json
for t in iv_harmonics ddo154_live_qumond_seed analyze_qumond_spherical_reference;do
    show "tools/$t.py" >"$t.py"
done
cp "$base/runs/iv_live_1894544/halo_density_code.dat" .
show results/iv_live_1894544/inputs.sha256 |grep '  halo_density_code.dat$'|sha256sum --strict --status -c -
dirs=()
for id in 1792330 1792331 1792364 1792365 1792490; do
    name=peak_ddo154_tide_$id
    src=$base/analysis/$name
    grep -Fxq DDO154_STATIC_FIELDS_SOLVED "$src/COMPLETE"
    cmp "$src/artifacts.sha256" <(show "results/$name/artifacts.sha256")
    cmp "$src/deep.f90" <(show tools/peak_ddo154_tide.f90)
    (cd "$src"; test ! -e FAILED; sha256sum --strict --status -c artifacts.sha256 planes.sha256)
    sha256sum "$src"/{artifacts.sha256,planes.sha256} >>parents.sha256
    dirs+=("$src")
done
sha256sum job.sbatch *.txt *.py *.dat rings.json parents.sha256 >inputs.sha256
module purge
unset PYTHONHOME PYTHONPATH PYTHONOPTIMIZE LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLBACKEND=Agg MPLCONFIGDIR="$out/mpl"
/home/kjhan/miniconda3/bin/python -sB iv_offset.py "${dirs[@]}"
sha256sum --strict --status -c inputs.sha256 parents.sha256
sha256sum job.sbatch policy.txt revision.txt parents.sha256 inputs.sha256 offset.csv offset.json offset.pdf offset.png >artifacts.sha256
echo IV_OFFSET_VERIFIED >COMPLETE
