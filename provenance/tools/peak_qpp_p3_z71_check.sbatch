#!/bin/bash
#SBATCH --job-name=rar-p3-z71-read
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=6G
#SBATCH --time=00:20:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_qpp_p3_z71_check_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_qpp_p3_z71_check_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
module purge
module load python/3.11
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_qpp_p3_z71_check.sbatch")
root=$base/analysis/peak_qpp_p3_z71_check_$SLURM_JOB_ID
mkdir "$root";cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Replay existing checkpoint readers and test the new output numbers. No evolution, dumps or backups.' >policy.txt
for name in peak_dual_segment peak_dual_series peak_qpp_restart peak_qpp_p3_units peak_qpp_p3_epoch;do
    git -C "$repo" show "$rev:provenance/tools/$name.py" >"$name.py"
done
for name in peak_qpp_p3_resume.sh peak_qpp_p3_z71_deck.sh peak_qpp_p3_z71_q.sbatch peak_qpp_p3_z71_l.sbatch;do
    git -C "$repo" show "$rev:provenance/tools/$name" >"$name"
    bash -n "$name"
done
py=/home/kjhan/miniconda3/bin/python
q=$base/runs/peak_qpp_p3_epoch_q_1793174
l=$base/runs/peak_qpp_p3_epoch_l_1793175
old=$base/runs/peak_calibrated_segment_1789254
probe=$base/runs/peak_qpp_p3_resume_l_1793286
cp "$old"/check_{qumond_cosmo_step,grafic_zoom_reader}.py .
sha256sum *.py *.sh *.sbatch revision.txt policy.txt "$q/artifacts.sha256" "$l/artifacts.sha256" "$old/artifacts.sha256" "$probe/artifacts.sha256" >inputs.sha256
for branch in q l;do
    (cd "${!branch}"
     grep -Fxq "QPP_P3_EPOCH_VERIFIED $branch" COMPLETE
     sha256sum --strict --status -c artifacts.sha256 full.sha256
     "$py" -IsB "$root/peak_qpp_p3_epoch.py" "$branch" > "$root/$branch.json"
     cmp "$root/$branch.json" stellar.json)
    (cd "$root";mkdir "$branch";cd "$branch"
     cp "${!branch}"/{reference,summary}.json .
     mkdir output_00003
     # A link to the early snapshot must be rejected by the later reader.
     ln -s "${!branch}/output_00001/data_00001.h5" output_00003/data_00003.h5
     if "$py" -IsB "$root/peak_qpp_p3_epoch.py" "$branch" 320 2>reject.txt;then exit 1;fi
     grep -Fq 'Not equal to tolerance' reject.txt)
done
(cd "$old"
 sha256sum --strict --status -c artifacts.sha256 full.sha256
 "$py" -sB "$root/peak_dual_segment.py" > "$root/q_segment.json"
 cmp "$root/q_segment.json" summary.json)
(cd "$probe"
 sha256sum --strict --status -c artifacts.sha256 logs.sha256
 "$py" -IsB "$root/peak_qpp_restart.py" p3 > "$root/l_resume.json"
 cmp "$root/l_resume.json" summary.json
 "$py" -IsB "$root/peak_qpp_p3_units.py" l > "$root/l_units.json"
 cmp "$root/l_units.json" checkpoint_units.json)
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt policy.txt job.sbatch inputs.sha256 *.json >artifacts.sha256
echo P3_EARLY_REPLAY_VERIFIED >COMPLETE
