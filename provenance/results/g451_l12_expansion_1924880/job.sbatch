#!/bin/bash
#SBATCH --job-name=rar-g451-l12-expansion
#SBATCH --partition=debug,normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --kill-on-invalid-dep=yes
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_l12_expansion_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_l12_expansion_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
module purge
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
py=/home/kjhan/miniconda3/bin/python
[[ $# == 1 && $1 =~ ^[0-9a-f]{40}$ && $SLURM_JOB_ID =~ ^[1-9][0-9]*$ ]]
[[ $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 2 ]]
rev=$1
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g451_l12_expansion.sbatch)
out=$base/analysis/g451_l12_expansion_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
free=$(df --output=avail -B1 . |tail -1)
(( free > 67108864 ))
echo "Two verified G451 L12 outputs and initial fields read only. Zero snapshots and backups. Budget 64 MiB. Free bytes $free." >policy.txt
cp "$0" job.sbatch
echo "$rev" >revision.txt
for name in g451_l12_expansion test_g451_l12_expansion g451_expansion ramses_snapshot_units \
        lcdm_g205_spatial_refinement_z49 lcdm_g434_trace_density zoom_paired_ages;do
    show "tools/$name.py" >"$name.py"
done
show results/g451_expansion_1884603/expansion.json >expansion.json
show results/g451_expansion_1884603/inputs.sha256 >old.sha256
show results/g434_parent_peak_registration_1766875/registration.json >registration.json
show results/qumond_peak_l13_ic_1768731/registration.json >shifts.json
show results/g451_trace_ic_models_1802002/report.json >seed.json
show results/g451_region_history_1860287/parent_cells.csv.gz >parent_cells.csv.gz
show results/g451_l13_ic_pair_1912083/phase_prefix.json >phase_prefix.json
show results/g451_l13_ic_pair_1912083/fields.sha256 >fields.sha256
show results/g451_shared_ic_fields_1913664/comparison.json >initial_l.json
show results/g451_shared_ic_fields_1913665/comparison.json >initial_q.json
echo 'f0066464c8f97129c47e208ea493d4f29957f7701e8ced2e82292ef795f4590c  expansion.json
157a7892fd289218192886bf12e44b4b1f8b81003c7b26f0e37ae47cb27f2a4d  old.sha256
381a10e431e1749cea9d3d5cb00a5bc1e04ce1473ee111418f5a560a7e878fd0  fields.sha256
e3a4b16d5606c293cad5ac5afffb534e0db51c9faa07efeab8382ea1ebbd99ab  phase_prefix.json
1b0dcb4c0f018ede26df9c1ed091ad435485b8ca8c4aedbdf572e6f72e24bc75  initial_l.json
cab9785c4e1a1d1e83dc25fdf5ca7dd449cda2b33b7834532edb50daa3efe63f  initial_q.json' |sha256sum --strict --status -c -
for name in registration.json shifts.json seed.json parent_cells.csv.gz;do
    grep -Fxq "$(sha256sum "$name")" old.sha256
done
"$py" -sB -m unittest -v test_g451_l12_expansion >tests.txt 2>&1
for m in l q;do
    if [[ $m == l ]];then
        id=1914121
        pin=b0ab26a5ee2503848154bd94e8bad27fec2c0c6a740b615e9be782a15d665f9f
    else
        id=1914122
        pin=d18eac622c18632ae09733c4f6146a0ea15f733b7d861b5f97ffe972b4fcae81
    fi
    dir=$base/runs/g451_l12_epoch_${m}_$id
    field=$base/initial_conditions/g451_l13_ic_pair_1912083/$m/ics/level_012
    file=output_00001/data_00001.h5
    [[ ! -e $dir/FAILED && $(realpath -e "$dir/$file") == "$dir/$file" ]]
    [[ $(realpath -e "$dir/ic12/ic_deltab") == "$field/ic_deltab" ]]
    (cd "$dir"
     grep -Fxq "G451_L12_EPOCH_VERIFIED $m" COMPLETE
     echo "$pin  inputs.sha256"|sha256sum --strict --status -c -
     grep -Fxq "$(sha256sum reader_fields.sha256)" inputs.sha256
     for name in inputs.sha256 summary.json checkpoint.sha256;do
         grep -Fxq "$(sha256sum "$name")" artifacts.sha256
     done
     grep -Fq "  $file" checkpoint.sha256
     grep -Fq "  output_00001/info_00001.txt" checkpoint.sha256
     sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256)
    for name in ic_deltab ic_pvar_00001;do
        digest=$(awk -v f="$m/ics/level_012/$name" '$2==f{print $1}' fields.sha256)
        [[ $digest =~ ^[0-9a-f]{64}$ ]]
        echo "$digest  $field/$name" >>sources.sha256
        if [[ $name == ic_deltab ]];then grep -Fxq "$digest  ic12/ic_deltab" "$dir/reader_fields.sha256";fi
    done
    sha256sum "$dir"/{artifacts.sha256,COMPLETE,summary.json,checkpoint.sha256,inputs.sha256,reader_fields.sha256} >>parents.sha256
    sed "s|  output_|  $dir/output_|" "$dir/checkpoint.sha256" >>outputs.sha256
    echo "$m $dir $field" >>paths.txt
done
sha256sum --strict --status -c sources.sha256
sha256sum job.sbatch *.py *.txt *.json *.gz old.sha256 fields.sha256 parents.sha256 sources.sha256 outputs.sha256 >inputs.sha256
"$py" -sB g451_l12_expansion.py
sha256sum --strict --status -c inputs.sha256 parents.sha256 sources.sha256 outputs.sha256
sha256sum job.sbatch revision.txt policy.txt tests.txt inputs.sha256 sources.sha256 parents.sha256 outputs.sha256 \
    paths.txt gas.csv comparison.json >artifacts.sha256
sha256sum --strict --status -c artifacts.sha256
echo G451_L12_EXPANSION_VERIFIED >COMPLETE
