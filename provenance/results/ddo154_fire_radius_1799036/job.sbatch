#!/bin/bash
#SBATCH --job-name=rar-ddo-radius
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_fire_radius_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_fire_radius_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
unset PYTHONOPTIMIZE LD_LIBRARY_PATH PYTHONPATH
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
root=/home/kjhan/BackUP/rar
repo=$root/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/ddo154_fire_radius.sbatch)
out=$base/analysis/ddo154_fire_radius_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 536870912
echo 'Unscaled FIRE-2 halo and ring integrals on existing particles. DDO 154 input-profile fields only. No measured rotation, no snapshots or backups. 512 MiB allowance.' >policy.txt
cp "$0" job.sbatch
echo "$rev" >revision.txt
show tools/ddo154_fire.py >task.py
show ddo154_fire_plan_2026-12-21.md >plan.md
get(){
    local d=$1 f=$2
    case "$f" in
      *npz) ln -s "$base/analysis/$d/$f" . ;;
      *) show "results/$d/$f" >"$f" ;;
    esac
    show "results/$d/artifacts.sha256" |awk -v f="$f" '$2==f'|sha256sum --strict --status -c -
}
get rar_fire_profile_1795258 host.json
get rar_fire_expand_1797057 m11b_native.npz
get rar_fire_shell_1797148 shell.npz
get ddo154_fire_1798998 halo.csv
mv halo.csv reference.csv
sha256sum revision.txt job.sbatch policy.txt plan.md task.py *.npz host.json reference.csv >inputs.sha256
py=/home/kjhan/miniconda3/bin/python
"$py" -IsB task.py --halo-only-mpc 4.04 >baseline.json
cmp halo.csv reference.csv
mv halo.csv recovered.csv
"$py" -IsB task.py --halo-only-mpc 3.70 >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt job.sbatch inputs.sha256 policy.txt summary.json baseline.json recovered.csv halo.csv >artifacts.sha256
echo DDO154_FIRE_RADIUS_VERIFIED >COMPLETE
