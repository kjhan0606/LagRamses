#!/bin/bash
#SBATCH --job-name=rar-z71-half-check
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem-per-cpu=6G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/qpp_half_preflight_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/qpp_half_preflight_%j.err
set -Eeuo pipefail
umask 077
module purge
module load python/3.11
unset LD_LIBRARY_PATH PYTHONOPTIMIZE PYTHONPATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show peak_qpp_half_preflight.sbatch)
root=$base/analysis/qpp_half_preflight_$SLURM_JOB_ID
mkdir "$root";cd "$root"
trap 'echo "$LINENO" >FAILED' ERR
echo "$rev" >revision.txt
cp "$0" job.sbatch
old=$base/runs/peak_qpp_p3_z84_l_1793479
current=$base/runs/peak_qpp_p3_z71_l_1793735
py=/home/kjhan/miniconda3/bin/python
for src in peak_qpp_restart.py peak_qpp_p3_epoch.py peak_qpp_p3_units.py peak_qpp_p3_z71_deck.sh peak_qpp_half_check.sh;do
    show "$src" >"$src"
done
(cd "$old"
 grep -Fxq 'QPP_P3_Z84_VERIFIED l' COMPLETE
 sha256sum --strict --status -c artifacts.sha256 full.sha256 inputs.sha256
 "$py" -IsB "$root/peak_qpp_restart.py" p3-160 >"$root/previous.json"
 cmp summary.json "$root/previous.json"
 "$py" -IsB "$root/peak_qpp_p3_units.py" l 160 >"$root/units.json"
 cmp checkpoint_units.json "$root/units.json"
 "$py" -IsB "$root/peak_qpp_p3_epoch.py" l 160 >"$root/stellar.json"
 cmp stellar.json "$root/stellar.json")
cmp "$old/ramses_final3d" "$current/ramses_final3d"
cmp "$current/effective.nml" <(bash peak_qpp_p3_z71_deck.sh l <"$old/effective.nml")
bash peak_qpp_p3_z71_deck.sh l_half <"$old/effective.nml" >effective.nml
cmp effective.nml <(sed -e 's/^  nstepmax=440$/  nstepmax=620/' -e 's/^  aexp_step_limit=0.0009$/  aexp_step_limit=0.00045/' "$current/effective.nml")
for key in nrestart=2 match_aout=.true. nstepmax=620 noutput=1 aout=0.01387312356273937 tout=1.0d100 foutput=1000000000 fbackup=1000000000 aexp_step_limit=0.00045;do
    grep -Fxq "  $key" effective.nml
done
# Reject a log with one negative update even if the marker and deck are correct.
mkdir fixture
cp revision.txt effective.nml fixture/
(cd fixture
 echo 'QPP_P3_Z71_HALF_VERIFIED l' >COMPLETE
 echo 'godunov+sync lev= 8' >rank_0.log
 if bash ../peak_qpp_half_check.sh "$rev";then exit 1;fi
 echo clean >rank_0.log
 bash ../peak_qpp_half_check.sh "$rev")
sha256sum job.sbatch revision.txt *.py *.sh *.json effective.nml "$old"/{artifacts,full}.sha256 "$current/effective.nml" >artifacts.sha256
echo HALF_STEP_RESTART_CHECKED >COMPLETE
