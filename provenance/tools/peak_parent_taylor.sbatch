#!/bin/bash
#SBATCH --job-name=rar-parent-taylor
#SBATCH --no-requeue
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=9G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_parent_taylor_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_parent_taylor_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
module purge
module load python/3.11
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/peak_parent_taylor.sbatch)
case "$2" in
    replay) src=$base/analysis/peak_parent_exchange_1791420; marker=REFERENCE_EPOCH_VERIFIED ;;
    late) [[ $3 =~ ^[0-9]+$ ]]; src=$base/analysis/peak_parent_exchange_$3; marker=PARENT_Z9_VERIFIED ;;
    *) exit 2 ;;
esac
out=$base/analysis/peak_parent_taylor_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "Failure at $LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
test "$(df -B1 --output=avail .|tail -1)" -gt 134217728
(cd "$src"
 grep -Fxq "PARENT_EXCHANGE_VERIFIED $2" COMPLETE
 exchange_rev=$rev
 if [[ $2 == replay ]]; then exchange_rev=150a99ef213f1d848cfa4b8d1c6c33136bd0724a; fi
 grep -Fxq "$exchange_rev" revision.txt
 cmp job.sbatch <(git -C "$repo" show "$exchange_rev:provenance/tools/peak_parent_exchange.sbatch")
 sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
for b in q l;do
    ln -s "$(realpath "$src/$b")" "$b"
    (cd "$b";grep -Fxq "$marker $b" COMPLETE
     sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
done
if [[ $2 == late ]]; then (cd q; sha256sum --strict --status -c logs.sha256); fi
cp "$src"/{pilot.tsv,exchange.csv,summary.json,parents.txt,mode.txt} .
cmp pilot.tsv <(show results/peak_parent_exchange_1791420/pilot.tsv)
if [[ $2 == replay ]];then
    cmp exchange.csv <(show results/peak_parent_exchange_1791420/exchange.csv)
    show results/peak_parent_exterior_1791436/exterior.csv >exterior.csv
    echo '7fe88d0b5842670bc2ac2cdde18dac313c8595daeab9844f5f8561b0a3a45fa3  exterior.csv'|sha256sum --strict --status -c -
fi
for name in peak_parent_exchange peak_uniform_force peak_reference_aperture_evolution \
    g434_matched_density lcdm_g434_mode_pairs rar_zoom_source analyze_qumond_spherical_reference \
    lcdm_g205_spatial_refinement_z49 ramses_snapshot_units;do
    show "tools/$name.py" > "$name.py"
    cmp "$name.py" "$src/$name.py"
done
for name in peak_parent_taylor peak_parent_exterior;do show "tools/$name.py" > "$name.py";done
sha256sum revision.txt job.sbatch *.py pilot.tsv *.csv summary.json parents.txt mode.txt "$src/artifacts.sha256" \
    {q,l}/{inputs.sha256,artifacts.sha256,summary.json} >inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB peak_parent_taylor.py
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt job.sbatch inputs.sha256 parents.txt pilot.tsv mode.txt response.csv response.json >artifacts.sha256
echo "PARENT_TAYLOR_VERIFIED $2" >COMPLETE
