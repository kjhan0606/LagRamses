#!/bin/bash
#SBATCH --job-name=rar-g451-migrate
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=00:25:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_migrate_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_migrate_%j.err
# Materialise and measure a restart without invoking the simulation or touching its queue.
set -Eeuo pipefail
umask 077
ulimit -c 0
module purge
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE LD_LIBRARY_PATH
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1; model=$2; index=$3; ranks=$4
[[ $rev =~ ^[0-9a-f]{40}$ && $ranks =~ ^(32|64|128)$ ]]
show(){ git -C "$repo" show "$rev:$1"; }
cmp "$0" <(show provenance/tools/g451_migrate.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
mode=new
case "$model:$index" in
 l:3) phase=extend; success=EXTENDED; id=1804770; mode=reuse; test "$ranks" = 32 ;;
 q:4) phase=step621; success=STEP621; id=1804835 ;;
 l:4) phase=step621; success=STEP621; id=1804836 ;;
 q:5) phase=z39; success=Z39; id=1804893 ;;
 l:5) phase=z39; success=Z39; id=1804895 ;;
 *) exit 2 ;;
esac
out=$base/analysis/g451_migrate_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
echo "$rev" >revision.txt
cp "$0" job.sbatch
for file in g451_migrate.py g451_repack.py g451_hilbert.py zoom_epoch.py peak_qpp_p3_epoch.py zoom_resume.py;do
    show "provenance/tools/$file" >"$file"
done
show patch/cuRamses/hilbert.f90 >hilbert.f90
for file in check_grafic_zoom_reader.py check_qumond_cosmo_step.py;do show "tests/$file" >"$file";done
sourcepath=$base/runs/g451_${phase}_${model}_$id
num=$(printf '%05d' "$index")
verify(){
    (cd "$1"; test ! -f FAILED
     grep -Fxq "G451_${2}_VERIFIED $3" COMPLETE
     sha256sum --strict --status -c artifacts.sha256 inputs.sha256 logs.sha256
     cmp zoom_hydro_runtime.sh <(show provenance/tools/zoom_hydro_runtime.sh))
    sha256sum "$1"/{artifacts,inputs,logs,checkpoint}.sha256 >>parents.sha256
}
verify "$sourcepath" "$success" "$model"
(cd "$sourcepath";sha256sum --strict --status -c checkpoint.sha256)
ln -s "$sourcepath" parent
ln -s "$sourcepath/output_$num" original
if test -f original/POISSON_PHI_VALID;then sha256sum original/POISSON_PHI_VALID >>parents.sha256;fi
if [[ $model == l ]];then
    verify "$base/runs/g451_step621_q_1804835" STEP621 q
    qdir=$base/runs/g451_step621_q_1804835
    if [[ $index == 5 ]];then
        qdir=$base/runs/g451_z39_q_1804893
        verify "$qdir" Z39 q
    fi
    cp "$qdir/summary.json" partner.json
fi
case $index in
 3) existing=$base/analysis/g451_repack_1896246
    test "$existing/original" -ef original
    echo "9d1f04669139202cd62736accb29b35b30f727acfad066643ce0d1578e396353  $existing/artifacts.sha256" >>parents.sha256
    (cd "$existing";grep -Fxq G451_REPACK_VERIFIED_l_32 COMPLETE
     sha256sum --strict --status -c artifacts.sha256 parents.sha256 checkpoint.sha256)
    cp "$existing"/{layout.json,fields.json} .
    ln -s "$existing/output_00003" output_00003
    executed=$base/runs/g451_step621_l_1804836
    grep -E '  effective[.]nml$' "$executed/inputs.sha256" |(cd "$executed";sha256sum --strict --status -c -)
    sha256sum "$executed/effective.nml" >>parents.sha256
    cp "$executed/effective.nml" executed.nml ;;
 4) show "provenance/results/g451_z39_1804886/${model}_control.nml" >z39_control.nml ;;
esac
sha256sum --strict --status -c parents.sha256
bytes=$(stat -c %s "original/data_$num.h5")
free=$(df -B1 --output=avail . |tail -1)
test "$free" -gt "$((2*bytes+4*1024**3))"
extra=$bytes
if [[ $mode == reuse ]];then extra=0;fi
echo "$sourcepath $index $model $ranks $mode" >run.txt
echo "Rank migration only. Original $bytes bytes, temporary copy estimate $extra bytes, $free bytes free. No integration, no new physical epoch or backup." >policy.txt
shopt -s nullglob
sha256sum job.sbatch revision.txt *.py *.f90 *.nml *.json parents.sha256 policy.txt run.txt >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB g451_migrate.py "$model" "$index" "$ranks" "$mode" |tee checks.txt
cmp parent/zoom_hydro_runtime.sh <(show provenance/tools/zoom_hydro_runtime.sh)
sha256sum --strict --status -c inputs.sha256 parents.sha256
(cd "$sourcepath";sha256sum --strict --status -c checkpoint.sha256)
sha256sum output_"$num"/{COMPLETE,info_"$num".txt,data_"$num".h5} >checkpoint.sha256
if test -f original/POISSON_PHI_VALID;then sha256sum output_"$num"/POISSON_PHI_VALID >>checkpoint.sha256;fi
sha256sum revision.txt job.sbatch run.txt parents.sha256 inputs.sha256 checkpoint.sha256 policy.txt policy.json \
    effective.nml parent_ranks.nml measured.json migration.json fields.json layout.json checks.txt >artifacts.sha256
echo "G451_MIGRATION_VERIFIED_${model}_${index}_${ranks}" >COMPLETE
