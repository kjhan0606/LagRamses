#!/bin/bash
#SBATCH --job-name=rar-review-12
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=00:12:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p1_thermal_review_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p1_thermal_review_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_p1_thermal_review.sbatch")
ms=/home/kjhan/BackUP/rar/manuscript
paper=d3e7cd0517286cf5a9605578543ab58943480ee8
archive=cf7c01c844ed70145a3a881e354fd5d24003247f
root=$base/analysis/rar_p1_thermal_review_${SLURM_JOB_ID:?}
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 536870912
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" "$paper" "$archive" > revision.txt
git -C "$repo" archive "$archive" -- provenance/results/paired_interp_1761353 provenance/results/rar_p1_review_1760959 |tar xf -
p=provenance/results/rar_p1_review_1760959
q=provenance/results/paired_interp_1761353
(cd "$p";sha256sum --status -c archive.sha256)
(cd "$q";sha256sum --status -c archive.sha256)
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE
export PYTHON=/home/kjhan/miniconda3/bin/python
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
"$PYTHON" -IB -c 'import sys,numpy,scipy,matplotlib;print(sys.version,numpy.__version__,scipy.__version__,matplotlib.__version__)' > versions.txt
bash "$q/rebuild.sh" thermal > thermal.log 2>&1
grep -Fxq 'Matched the three entropy and growth tables.' thermal.log
unzip -q "$p"/RAR_Paper_I_replay_7b0c6b97.zip -d source
git -C "$ms" archive "$paper" -- paper1.tex core_separation.pdf ddo154_pressure.pdf ddo52_shape.pdf pilot_rar.pdf |tar xf -
echo '0e8fe09b82ed7a9d497bb3057593f11b19569cef37a606484e672fc9130dff8e  paper1.tex'|sha256sum --status -c
(cd source
 sha256sum --status -c SHA256SUMS
 cmp <(sed '/^\\section\*{Data availability}/,/^\\bibliographystyle/d' paper1.tex) <(sed '/^\\section\*{Data availability}/,/^\\bibliographystyle/d' ../paper1.tex)
 cp ../paper1.tex .
 sed -i 's/^fead1230e2b85f3cb46a8d11a313d721f152254dcc74c4b87ac5a76edd6a5d24  paper1.tex$/0e8fe09b82ed7a9d497bb3057593f11b19569cef37a606484e672fc9130dff8e  paper1.tex/' SHA256SUMS
 sha256sum --status -c SHA256SUMS)
sha256sum revision.txt job.sbatch paper1.tex *.pdf source/SHA256SUMS "$q/archive.sha256" "$p/archive.sha256" > inputs.sha256
bash source/rebuild.sh trial > paper1.log 2>&1
for f in *.pdf;do cmp "$f" "trial/$f";done
for f in tables.json covariance/{verification.txt,bounds.csv,summary.json} halo/{bounds.json,common.json} stellar/{calibration.json,profiles.json,sensitivity.csv,summary.json};do cmp "trial/$f" "$p/trial/$f";done
grep -Fxq 'Paper I. Four figures and eight tables verified.' paper1.log
grep -Fxq 'Paper I. Recovered the NGC 7793 fields and halo assignments on four grids.' paper1.log
sha256sum --status -c inputs.sha256
sha256sum inputs.sha256 versions.txt thermal.log paper1.log trial/tables.json trial/*.pdf thermal/*.csv > artifacts.sha256
echo RAR_P1_THERMAL_REVIEW_VERIFIED > COMPLETE
