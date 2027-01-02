#!/bin/bash
#SBATCH --job-name=rar-g451-z29-sites
#SBATCH --partition=normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=10G
#SBATCH --time=00:15:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_sites_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_sites_%j.err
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
cmp "$0" <(show tools/g451_crossed_sites.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
out=$base/analysis/g451_crossed_sites_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Read four G451 snapshots. No new snapshots or backups. Write compact medians and contrasts.' >policy.txt
for name in g451_crossed_sites test_g451_crossed_sites g451_plane_scan test_g451_plane_scan \
    g451_radial_flow zoom_paired_ages rar_zoom_ring_forces rar_zoom_gas_rotation \
    lcdm_g205_spatial_refinement_z49 ramses_snapshot_units ngc2403_radial_contrast; do
    show "tools/$name.py" >"$name.py"
done
python=/home/kjhan/miniconda3/bin/python
"$python" -sB -m unittest -v test_g451_plane_scan test_g451_crossed_sites >validation.txt 2>&1
show results/g451_plane_scan_1924027/measured/z39/samples.npz >original.npz
echo '78847fd826e8f3bdbb121338c087d048181e027a02980563f1c51bd660276cbb  original.npz' | sha256sum --strict --status -c -

check_pair(){
    local stage=$1 pair=$2 pin=$3 left=$4 right=$5 n=$6
    local src=$base/analysis/g451_pair_update_$pair
    local l=$base/runs/g451_${stage}_l_$left q=$base/runs/g451_${stage}_q_$right
    mkdir "$stage"
    (cd "$src"
     test ! -e FAILED
     grep -Fxq "G451_PAIR_VERIFIED $stage" COMPLETE
     grep -Fxq "$pin" revision.txt
     cmp job.sbatch <(git -C "$repo" show "$pin:provenance/tools/g451_pair_update.sbatch")
     sha256sum --strict --status -c artifacts.sha256
     for f in job.sbatch revision.txt snapshots.txt sources.sha256 report.json measurements.json; do
         grep -Fxq "$(sha256sum "$f")" artifacts.sha256
     done)
    grep -Fxq "$stage $l/output_$n/data_$n.h5 $q/output_$n/data_$n.h5" "$src/snapshots.txt"
    for f in snapshots.txt report.json measurements.json; do
        cp "$src/$f" "$stage/$f"
        cmp "$stage/$f" "$src/$f"
    done
    sha256sum "$src"/{COMPLETE,revision.txt,artifacts.sha256,sources.sha256,report.json,measurements.json,snapshots.txt} >>parents.sha256
    local m dir
    for m in l q;do
        dir=${!m}
        for f in COMPLETE artifacts.sha256 checkpoint.sha256; do
            grep -Fxq "$(sha256sum "$dir/$f")" "$src/sources.sha256"
        done
        (cd "$dir"
         test ! -e FAILED
         grep -Fxq "G451_${stage^^}_VERIFIED $m" COMPLETE
         file=output_$n/data_$n.h5
         [[ -f $file && ! -L $file ]]
         grep -Eq "^[0-9a-f]{64}  output_$n/data_$n\.h5$" checkpoint.sha256
         sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256)
        sha256sum "$dir"/{COMPLETE,artifacts.sha256,checkpoint.sha256} >>parents.sha256
    done
}
check_pair z39 1923299 e7331a8325078fe6eef3141507d146ec789888ad 1913267 1910324 00005
check_pair z29 1924292 2666abff7912249693b7edc988eb4acca9787401 1923828 1913546 00006
for f in COMPLETE artifacts.sha256; do
    grep -Fxq "$(sha256sum "$base/analysis/g451_pair_update_1923299/$f")" "$base/analysis/g451_pair_update_1924292/sources.sha256"
done
sha256sum *.py job.sbatch revision.txt policy.txt original.npz */*.json */snapshots.txt >inputs.sha256
"$python" -sB g451_crossed_sites.py >contrast.json
sha256sum --strict --status -c parents.sha256 inputs.sha256
files=(inputs.sha256 parents.sha256 validation.txt contrast.json)
if grep -Fq '"status": "measured"' contrast.json; then
    files+=(crossed.npz)
    marker=G451_CROSSED_SITES_MEASURED
else
    grep -Fq '"status": "outside_starless_sample"' contrast.json
    test ! -e crossed.npz
    marker=G451_CROSSED_SITES_OUTSIDE_STARLESS_SAMPLE
fi
sha256sum "${files[@]}" >artifacts.sha256
echo "$marker" >COMPLETE
