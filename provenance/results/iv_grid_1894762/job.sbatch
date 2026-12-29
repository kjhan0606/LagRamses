#!/bin/bash
#SBATCH --job-name=rar-iv-grid
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=20G
#SBATCH --time=00:30:00
#SBATCH --nice=1000
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/iv_grid_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/iv_grid_%j.err
set -Eeuo pipefail
umask 077
module purge
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE PYTHONHOME
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 IV_DISC_MESH=256
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
stage=$2
id=$3
[[ $rev =~ ^[0-9a-f]{40}$ && $id =~ ^[0-9]+$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/iv_grid.sbatch)
case $stage in
 first) prior=1894544; profile=1894597 ;;
 20myr) prior=1894557; profile=1894598 ;;
 *) exit 2 ;;
esac
out=$base/analysis/iv_grid_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail . |tail -1)" -gt 536870912
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo "256 $stage $id versus 128 $prior" > parent.txt
echo "Read-only gas analysis. No snapshots or backups. Annuli 156.25 pc wide." >policy.txt
for t in iv_live iv_radial iv_budget iv_recover iv_spectrum iv_grid g451_contrast ddo154_live_qumond_seed analyze_qumond_spherical_reference; do
    show "tools/$t.py" >"$t.py"
done
mkdir coarse
show "results/iv_radial_$profile/response.csv" >coarse/response.csv
show results/iv_budget_1894630/terms.csv >coarse/terms.csv
show results/iv_budget_1894630/budget.json >coarse/budget.json
show results/iv_spectrum_1894589/recovery.csv >coarse/recovery.csv
extra=()
for m in weak strong halo; do
    src=$base/runs/iv_live256_$id
    if [[ $stage == 20myr ]]; then src=${src}_$m; fi
    grep -Fxq "IV_LIVE_${stage}_VERIFIED" "$src/COMPLETE"
    test ! -e "$src/FAILED"
    (cd "$src"; sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
    cmp "$src/job.sbatch" <(show tools/iv_live.sbatch)
    for t in iv_live g451_contrast ddo154_live_qumond_seed analyze_qumond_spherical_reference; do
        cmp "$src/$t.py" "$t.py"
    done
    mkdir "$m" "coarse/$m"
    for f in initial.csv final.csv report.json; do
        show "results/iv_live_$prior/$m/$f" >"coarse/$m/$f"
        cp "$src/$m/$f" "$m/"
    done
    cp "$src/artifacts.sha256" "$m/parent.sha256"
    if [[ $m == weak ]]; then
        ln -s "$src/ic" ic
        cp "$src"/{seed.json,star_profile_code.dat,halo_density_code.dat} .
    else
        test "$(readlink -f ic)" = "$(readlink -f "$src/ic")"
        for f in seed.json star_profile_code.dat halo_density_code.dat; do cmp "$f" "$src/$f"; done
    fi
    if [[ $stage == 20myr ]]; then
        (cd "$src/$m"; sha256sum --strict --status -c snapshot.sha256)
        ln -s "$src/$m/output_00001" "$m/"
        cp "$src/$m/run.log" "$m/"
        extra+=("$m/run.log" "$m/output_00001/data_00001.h5")
    fi
done
sha256sum *.py job.sbatch *.txt *.dat seed.json ic/ic_* coarse/*.* coarse/*/* \
    {weak,strong,halo}/{report.json,initial.csv,final.csv,parent.sha256} "${extra[@]}" >inputs.sha256
py=/home/kjhan/miniconda3/bin/python
"$py" -sB iv_live.py compare
"$py" -sB iv_radial.py "$stage"
checks=()
if [[ $stage == 20myr ]]; then
    "$py" -sB iv_budget.py all
    "$py" -sB iv_recover.py live
    checks+=(terms.csv budget.json recovery.csv spectra_rings.csv)
fi
"$py" -sB iv_grid.py "$stage"
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt policy.txt parent.txt inputs.sha256 grid.json response.csv summary.json delta.json \
    "${checks[@]}" >artifacts.sha256
echo "IV_GRID_${stage}_VERIFIED" >COMPLETE
