#!/bin/bash
#SBATCH --job-name=rar-g451-l4-check
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=16G
#SBATCH --time=00:25:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_l4_check_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_l4_check_%j.err
# Read existing G451 checkpoints. No simulation or snapshot writes.
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
mode=$2
show(){ git -C "$repo" show "$rev:$1"; }
cmp "$0" <(show provenance/tools/g451_l4_check.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
out=$base/analysis/g451_l4_check_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "$mode" >mode.txt
old=$base/runs/g451_step621_l_1804836
echo "ee40ee1e2b8866d4f07de3b20d2a7d65e8fcdd3a06bc74cc642ff1aba24ae336  $old/inputs.sha256" >parents.sha256
(cd "$old";sha256sum --strict --status -c inputs.sha256)
cp "$old"/{check_grafic_zoom_reader.py,check_qumond_cosmo_step.py} .
if [[ $mode == control ]];then
    a=$base/runs/g451_extend_l_1804770
    b=$base/analysis/g451_repack_1896246
    cat >>parents.sha256 <<EOF
879004b982502080b9df10c0e06cdb107e65ddcf389db8aa472a23551265c285  $a/artifacts.sha256
9d1f04669139202cd62736accb29b35b30f727acfad066643ce0d1578e396353  $b/artifacts.sha256
182fe66f0fce8519802db81efb0089428a8375e71eae7dd2d52ff645bf257448  $b/checkpoint.sha256
EOF
    grep -Fxq 'G451_EXTENDED_VERIFIED l' "$a/COMPLETE"
    grep -Fxq 'G451_REPACK_VERIFIED_l_32' "$b/COMPLETE"
    for d in "$a" "$b";do
        (cd "$d";sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256)
    done
    ln -s "$a" 8
    ln -s "$b" 32
else
    test "$mode" = paired
    for n in 8 32;do
        case "$n" in
          8) d=/gpfs/kjhan/RAR_QUMOND/runs/g451_l4_8_awQucDDa; id=1897531 ;;
          32) d=/gpfs/kjhan/RAR_QUMOND/runs/g451_l4_32_hpkSmkAy; id=1897532 ;;
        esac
        grep -Fxq "$id" "$d/claimed/jobid"
        grep -Fxq "G451_L4_MEASURED_$n" "$d/COMPLETE"
        test ! -e "$d/FAILED"
        grep -Fxq c0f8fbf190b280757db49209b51907ca85cb9eea "$d/revision.txt"
        cmp "$d/job.sbatch" <(git -C "$repo" show c0f8fbf190b280757db49209b51907ca85cb9eea:provenance/tools/g451_l4.sbatch)
        (cd "$d";sha256sum --strict --status -c artifacts.sha256 inputs.sha256 parents.sha256 logs.sha256 raw.sha256)
        sha256sum "$d"/{artifacts.sha256,logs.sha256,raw.sha256} >>parents.sha256
        ln -s "$d" "$n"
    done
    cmp 8/effective.nml 32/effective.nml
    cmp 8/ramses_final3d 32/ramses_final3d
    test 8/output_00003 -ef 32/output_00003
    cmp <(grep '^RAR_' 8/runtime.txt|grep -v '^RAR_HDF5_PRESERVE_HILBERT=') \
        <(grep '^RAR_' 32/runtime.txt|grep -v '^RAR_HDF5_PRESERVE_HILBERT=')
fi
sha256sum --strict --status -c parents.sha256
for key in g451_l4_check g451_q4_cells g451_scale g451_hilbert g451_repack; do
    show "provenance/tools/$key.py" >"$key.py"
done
show patch/cuRamses/hilbert.f90 >hilbert.f90
unset PYTHONPATH PYTHONOPTIMIZE PYTHONHOME LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
sha256sum job.sbatch revision.txt mode.txt parents.sha256 *.py hilbert.f90 >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB g451_l4_check.py "$mode"
sha256sum --strict --status -c parents.sha256 inputs.sha256
sha256sum job.sbatch revision.txt mode.txt inputs.sha256 parents.sha256 *.json >artifacts.sha256
echo "G451_L4_CHECKED_$mode" >COMPLETE
