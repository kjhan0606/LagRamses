#!/bin/bash
#SBATCH --job-name=rar-g451-plane-scan
#SBATCH --partition=normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=10G
#SBATCH --time=00:20:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_plane_scan_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_plane_scan_%j.err
set -Eeuo pipefail
umask 077
module purge
unset PYTHONOPTIMIZE PYTHONPATH PYTHONHOME LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $# == 1 && $rev =~ ^[a-f0-9]{40}$ && $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 2 ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g451_plane_scan.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
out=$base/analysis/g451_plane_scan_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Read four G451 snapshots. No new snapshots or backups. Write only compact diagnostics.' >policy.txt
for name in g451_plane_scan test_g451_plane_scan g451_radial_flow zoom_paired_ages \
    rar_zoom_ring_forces rar_zoom_gas_rotation lcdm_g205_spatial_refinement_z49 \
    ramses_snapshot_units ngc2403_radial_contrast; do
    show "tools/$name.py" >"$name.py"
done
python=/home/kjhan/miniconda3/bin/python
"$python" -sB -m unittest -v test_g451_plane_scan >validation.txt 2>&1

check_run(){
    local path=$1 stage=$2 n=$3 model=$4
    (cd "$path"
     test ! -e FAILED
     grep -Fxq "G451_${stage^^}_VERIFIED $model" COMPLETE
     [[ -f output_$n/data_$n.h5 && ! -L output_$n/data_$n.h5 ]]
     for file in "output_$n/data_$n.h5" "output_$n/info_$n.txt"; do grep -Fq "  $file" checkpoint.sha256; done
     sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256
     grep -E '  effective\.nml$' inputs.sha256 | sha256sum --strict --status -c -
     if [[ $model == q ]]; then
         grep -Eq '^[[:space:]]*mond_type=1[[:space:]]*$' effective.nml
         grep -Eq '^[[:space:]]*mond_mu_type=1[[:space:]]*$' effective.nml
         grep -Eq '^[[:space:]]*a0_mond=1\.2d-8[[:space:]]*$' effective.nml
         grep -Eq '^[[:space:]]*g_ext_mond=0\.,0\.,0\.[[:space:]]*$' effective.nml
     fi)
    sha256sum "$path"/{COMPLETE,artifacts.sha256,checkpoint.sha256,effective.nml}
}

stage_pair(){
    local stage=$1 pair=g451_pair_update_$2 n=$3 l=$base/runs/g451_${1}_l_$4 q=$base/runs/g451_${1}_q_$5
    local src=$base/analysis/$pair
    mkdir "$stage"
    (cd "$src"; test ! -e FAILED; grep -Fxq "G451_PAIR_VERIFIED $stage" COMPLETE
     sha256sum --strict --status -c artifacts.sha256)
    for f in measurements.json report.json snapshots.txt; do
        show "results/$pair/$f" >"$stage/$f"
        cmp "$stage/$f" "$src/$f"
    done
    grep -Fxq "$stage $l/output_$n/data_$n.h5 $q/output_$n/data_$n.h5" "$stage/snapshots.txt"
    show "results/$6" >"$stage/reference.json"
    check_run "$l" "$stage" "$n" l >"$stage/l.sha256" &
    local first=$!
    check_run "$q" "$stage" "$n" q >"$stage/q.sha256" &
    local second=$!
    local status=0
    wait "$first" || status=$?
    wait "$second" || status=$?
    (( status == 0 ))
    sha256sum "$src"/{artifacts.sha256,COMPLETE,revision.txt} >>parents.sha256
    cat "$stage"/{l,q}.sha256 >>parents.sha256
}
stage_pair step621 1890162 00004 1804836 1804835 g451_parent_cdm_1917118/parent_cdm.json
stage_pair z39 1923299 00005 1913267 1910324 g451_field_terms_1923860/fields.json
sha256sum *.py job.sbatch revision.txt policy.txt */*.json */snapshots.txt */*.sha256 >inputs.sha256
"$python" -sB g451_plane_scan.py >planes.json
sha256sum --strict --status -c parents.sha256 inputs.sha256
sha256sum inputs.sha256 parents.sha256 validation.txt planes.json */samples.npz >artifacts.sha256
echo G451_PLANE_SCAN_VERIFIED >COMPLETE
