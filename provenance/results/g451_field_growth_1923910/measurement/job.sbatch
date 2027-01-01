#!/bin/bash
#SBATCH --job-name=rar-g451-field-growth
#SBATCH --partition=normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=3G
#SBATCH --time=00:20:00
#SBATCH --nice=100
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_field_growth_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_field_growth_%j.err
# Read existing AMR fields and two closed log intervals. No RAMSES execution.
set -Eeuo pipefail
umask 077
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
[[ $# == 1 && $1 =~ ^[a-f0-9]{40}$ && $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 2 ]]
rev=$1
show(){ git -C "$repo" show "$rev:$1"; }
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
cmp "$0" <(show provenance/tools/g451_field_growth.sbatch)
out=$base/analysis/g451_field_growth_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Two existing output pairs and two log prefixes only. No new snapshots or backups.' >policy.txt
for name in g451_field_growth test_g451_field_growth;do show "provenance/tools/$name.py" >"$name.py";done
for name in check_qumond_cosmo_step check_grafic_zoom_reader;do show "tests/$name.py" >"$name.py";done
sha256sum job.sbatch policy.txt revision.txt *.py >inputs.sha256
py=/home/kjhan/miniconda3/bin/python
"$py" -sB -m unittest -v test_g451_field_growth >tests.txt 2>&1
runs=$base/runs
src=$base/builds/peak_morton_1793072/source/patch
cat >parents.sha256 <<EOF
2e038530077f85f4f5ff0890d25803fbc5b234dd4bcb0a50d7af27287eb21394  $src/lagRamses/qumond_composite_runtime.f90
82b5e37ceea2fc42b95d7c81615666e3a9e87263e9d69b023459005600dffe26  $src/cuRamses/units.f90
7b5be2fc8587bf7f1a873bdee80d1b50cbb95bc4cc46848e850815ac03186f78  $runs/g451_z39_q_1910324/ramses_final3d
7b5be2fc8587bf7f1a873bdee80d1b50cbb95bc4cc46848e850815ac03186f78  $runs/g451_z29_q_1913546/ramses_final3d
23fb855b91261952fee095488c8588e99223c76c82c910fc3c62ab7b1d974b1b  /gpfs/kjhan/RAR_QUMOND/runs/g451_step621_l_1804836/checkpoint.sha256
bbe8d8c153e4edaf4a5fcfe3be9280853e1c99394144bd76c417a4032271fee2  /gpfs/kjhan/RAR_QUMOND/runs/g451_step621_q_1804835/checkpoint.sha256
35fb1c6555917cee1d7b1584056a6970b20be020b00d3cf0bf37768abaa505b1  /gpfs/kjhan/RAR_QUMOND/runs/g451_z39_l_1913267/checkpoint.sha256
3de6f8bda8672bb0d118322c071882f9eb5a46305ed8a710c0a88a07e8f48f37  /gpfs/kjhan/RAR_QUMOND/runs/g451_z39_q_1910324/checkpoint.sha256
EOF
sha256sum --strict --status -c parents.sha256
for job in 1890162 1923299;do
    pair=$base/analysis/g451_pair_update_$job
    read -r stage l q <"$pair/snapshots.txt"
    grep -Fxq "G451_PAIR_VERIFIED $stage" "$pair/COMPLETE"
    cmp "$pair/snapshots.txt" <(show "provenance/results/g451_pair_update_$job/snapshots.txt")
    workers=()
    for path in "$l" "$q";do
        run=$(dirname "$(dirname "$path")")
        info=${path/data_/info_}
        info=${info%.h5}.txt
        grep -Fx "$(sha256sum "$info")" "$pair/sources.sha256" >>parents.sha256
        grep -Fx "$(sha256sum "$run/summary.json")" "$pair/sources.sha256" >>parents.sha256
        (cd "$run"; sha256sum --strict --status -c checkpoint.sha256) &
        workers+=("$!")
    done
    rc=0
    for pid in "${workers[@]}";do wait "$pid" || rc=1;done
    [[ $rc == 0 ]]
done
sha256sum --strict --status -c parents.sha256
"$py" -sB g451_field_growth.py "$runs" >report.json
sha256sum --strict --status -c inputs.sha256 parents.sha256
sha256sum inputs.sha256 parents.sha256 tests.txt report.json steps_*.csv >artifacts.sha256
echo G451_FIELD_GROWTH_MEASURED >COMPLETE
