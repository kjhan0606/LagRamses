#!/bin/bash
#SBATCH --job-name=rar-g451-q4-audit
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=00:25:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_q4_check_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_q4_check_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
mode=$2
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:$1"; }
cmp "$0" <(show provenance/tools/g451_q4_check.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
case $mode in
    control|paired) ranks=(16 64) ;;
    single64) ranks=(64) ;;
    single16) ranks=(16) ;;
    *) exit 2 ;;
esac
parent=$base/runs/g451_step621_q_1804835
ref=$base/runs/g451_wide_16_qBjPKOru
direct=$base/runs/g451_qdirect64_ADLJ07m8
out=$base/analysis/g451_q4_check_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "$mode" >mode.txt
cat >parents.sha256 <<EOF
ea914b4762f0295add8e8c88a9e7b2e03dee0f48ef583069e0fab9590863f4b6  $parent/artifacts.sha256
d1d95906d67f0bfe2dee06692f9c6191ef3bebe03e0a16c4872c4fcb320a12d1  $direct/artifacts.sha256
4351743eea03c34befaf20dbc5bd02d4b66ce17987ad91dd54efaa082ced7aa3  $ref/artifacts.sha256
EOF
for d in "$parent" "$ref" "$direct";do
    (cd "$d";sha256sum --strict --status -c artifacts.sha256 inputs.sha256 logs.sha256)
done
cp "$parent"/{check_grafic_zoom_reader.py,check_qumond_cosmo_step.py} .
cp "$parent/summary.json" original.json
cp "$ref/measurement.json" prior16.json
cp "$direct/measurement.json" prior64.json
if [[ $mode == control ]];then
    pack=$base/analysis/g451_migrate_1896632
    echo "43c7570fca6cf6fe8b474e2d8c495a278915cbe7049d74b4239b9766bb7d89a8  $pack/artifacts.sha256" >>parents.sha256
    (cd "$pack";sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256)
    (cd "$parent";sha256sum --strict --status -c checkpoint.sha256)
    ln -s "$ref" 16
    ln -s "$direct" 64
    ln -s "$parent" mesh16
    ln -s "$pack" mesh64
else
    for n in "${ranks[@]}";do
        case $n in
            16) d=$base/runs/g451_q4_16_h73MXTue; id=1897269 ;;
            64) d=$base/runs/g451_q4_64_4ZTDvKPM; id=1897270 ;;
        esac
        grep -Fxq "$id" "$d/claimed/jobid"
        grep -Fxq "G451_Q4_MEASURED_$n" "$d/COMPLETE"
        grep -Fxq 9a619653c8af5ab6e5df8c358b37342ceb614230 "$d/revision.txt"
        cmp "$d/job.sbatch" <(show provenance/tools/g451_q4.sbatch)
        cmp "$d/ramses_final3d" "$direct/ramses_final3d"
        test "$d/output_00004" -ef "$parent/output_00004"
        (cd "$d";sha256sum --strict --status -c artifacts.sha256 inputs.sha256 parents.sha256 logs.sha256 raw.sha256)
        sha256sum "$d"/{artifacts.sha256,logs.sha256,raw.sha256} >>parents.sha256
        ln -s "$d" "$n"
        ln -s "$d" "mesh$n"
    done
    if [[ $mode == paired ]];then
        cmp 16/effective.nml 64/effective.nml
        cmp <(grep '^RAR_' 16/runtime.txt |grep -v '^RAR_HDF5_PRESERVE_HILBERT=') \
            <(grep '^RAR_' 64/runtime.txt |grep -v '^RAR_HDF5_PRESERVE_HILBERT=')
    fi
fi
sha256sum --strict --status -c parents.sha256
for key in g451_q4_history g451_q4_cells g451_scale g451_wide g451_hilbert g451_repack zoom_resume; do
    show "provenance/tools/$key.py" >"$key.py"
done
show patch/cuRamses/hilbert.f90 >hilbert.f90
unset PYTHONPATH PYTHONOPTIMIZE PYTHONHOME LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
sha256sum job.sbatch revision.txt mode.txt parents.sha256 *.py hilbert.f90 original.json prior*.json >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB g451_q4_history.py "$mode"
if [[ $mode == control || $mode == paired ]];then
    /home/kjhan/miniconda3/bin/python -sB g451_q4_cells.py "$mode"
fi
sha256sum --strict --status -c parents.sha256 inputs.sha256
sha256sum job.sbatch revision.txt mode.txt inputs.sha256 parents.sha256 *.json >artifacts.sha256
echo "G451_Q4_CHECKED_$mode" >COMPLETE
