#!/bin/bash
#SBATCH --job-name=rar-g451-parent-coverage
#SBATCH --partition=debug,normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=10G
#SBATCH --time=00:15:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_parent_coverage_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_parent_coverage_%j.err
set -Eeuo pipefail
umask 077
module purge
unset LD_LIBRARY_PATH PYTHONPATH PYTHONHOME PYTHONOPTIMIZE
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
[[ $# == 1 && $rev =~ ^[0-9a-f]{40}$ && $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 2 ]]
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g451_parent_coverage.sbatch)
parent=$base/runs/lcdm_z0_parent_direct_1271100
mapping=$base/analysis/dmo_lagrangian_id_1269366
seed=$base/initial_conditions/g451_l13_ic_pair_1912083
out=$base/analysis/g451_parent_coverage_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Read three existing collisionless outputs and the G451 IC masks. No new snapshots or backups.' >policy.txt
for name in lcdm_g434_trace_density g451_parent_coverage test_g451_parent_coverage; do
    show "tools/$name.py" >"$name.py"
done
for name in parent.sha256 cohorts.npz z4.json z1.json z0.json; do
    show "results/g451_parent_mass_budget_1914351/cohorts/$name" >"$name"
done
show results/g451_l13_ic_pair_1912083/fields.sha256 | awk '$2 ~ /^[lq]\/ics\/level_01[23]\/ic_refmap$/{print; n++} END{if(n!=4)exit 1}' >masks.sha256
show results/g451_l13_ic_pair_1912083/inputs.sha256 | awk '$2=="points.txt" || $2=="regions.json"{print; n++} END{if(n!=2)exit 1}' >geometry.sha256
echo 'c0de6ba260c2d693eaa60d765d6a285a8db9883669ac41afe8287c386ab77ae4  cell_xyz_by_id.npy' >mapping.sha256
(cd "$mapping";test -f COMPLETE;sha256sum --strict --status -c "$out/mapping.sha256" artifacts.sha256)
(cd "$seed";grep -Fxq G451_L13_IC_PAIR_VERIFIED COMPLETE;sha256sum --strict --status -c "$out/geometry.sha256" "$out/masks.sha256")
(cd "$parent";test -f COMPLETE;sha256sum --strict --status -c "$out/parent.sha256")
for m in l q; do
    for level in 12 13; do
        stage=1914078
        if [[ $level == 13 ]]; then stage=1914681; fi
        view=$base/initial_conditions/g451_reader_inputs_$stage/$m/ic$level/ic_refmap
        [[ $(readlink -e "$view") == "$seed/$m/ics/level_0$level/ic_refmap" ]]
        printf '%s %s\n' "$view" "$(readlink -e "$view")" >>readers.txt
    done
done
sha256sum readers.txt *.py *.json *.npz job.sbatch revision.txt policy.txt {geometry,masks,mapping,parent}.sha256 >inputs.sha256
py=/home/kjhan/miniconda3/bin/python
"$py" -sB test_g451_parent_coverage.py -v >tests.log 2>&1
"$py" -sB g451_parent_coverage.py "$parent" "$seed" "$mapping/cell_xyz_by_id.npy" >coverage.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 tests.log coverage.json >artifacts.sha256
echo G451_PARENT_COVERAGE_VERIFIED >COMPLETE
