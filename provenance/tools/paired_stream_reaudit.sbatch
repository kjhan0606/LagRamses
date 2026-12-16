#!/bin/bash
#SBATCH --job-name=rar-wave-check
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/paired_stream_reaudit_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/paired_stream_reaudit_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
gas=$2
case "$gas" in newtonian) element=0;; qumond) element=1;; *) exit 2;; esac
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/paired_stream_reaudit.sbatch")
root=$base/runs/paired_stream_fine_1761800
ref=$base/runs/paired_fft128_1760865_9af5bb17
old=356ce7e25512b4d3afd1587a8a0cf65d8bfef849
err=$base/logs/paired_stream_fine_1761804_$element.err
out=$base/analysis/paired_stream_reaudit_$SLURM_JOB_ID
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 1073741824
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo "$gas" > branch.txt
cd "$root"
gate=mc/$gas/n2
p=mc/$gas/n68
echo '2b2e84524ae16c9399b9d0a388bfda28c66f6894051b1e0f0799b76d07832f7c  stage.sha256'|sha256sum --status -c
grep -Fxq STREAM_FINE_READY COMPLETE
grep -Fxq "$old" revision.txt
grep -Fxq "$old" "$p/revision.txt"
grep -Fxq "$old" "$gate/revision.txt"
grep -Fxq STREAM_PAIR_VERIFIED "$gate/COMPLETE"
sha256sum --status -c stage.sha256 parents.sha256 "$gate"/{inputs,raw,artifacts}.sha256 "$p"/{inputs,raw}.sha256
test -e "$p/REVIEW_REQUIRED" && test ! -e "$p/COMPLETE" || exit 3
test ! -s "$p/audit.json"
test ! -e "$p/density.npz"
grep -Fq 'phases((gate/"run.log").read_text(),2,6)' "$err"
grep -Fxq 'ValueError: Bad stage (0, 0, 1)' "$err"
grep -Fq 'Run completed' "$p/run/run.log"
if grep -Eiq 'failed to converge|FATAL:|ERROR:|NaN/Inf detected|\*\*\* DIAG|nonpositive thermal' "$p/run/run.log";then exit 4;fi
grep -Fxq " nstepmax=68" "$p/run/effective.nml"
grep -Fxq " slope_type=2" "$p/run/effective.nml"
grep -Fxq " riemann='hllc'" "$p/run/effective.nml"
test "$(stat -c%s "$p/run/entropy.bin")" = "$((2*4544*8**3*5*8))"
test "$(stat -c%s "$p/run/gas_base.bin")" = "$((69*4105*8))"
(cd "$ref";sha256sum --status -c stage.sha256 {qumond,newtonian}/{artifacts,raw}.sha256)
built=$(cat build.txt)
(cd "$built";sha256sum --status -c inputs.sha256 parents.sha256 fields.sha256)
cd "$out"
cp "$err" original.err
cp -a "$root/$p/execution"/{tests,provenance} .
tool=provenance/tools/paired_stream_pair.py
git -C "$repo" show "$rev:$tool" > "$tool"
# Permit only the correction to the base level in the preflight parser.
sed 's/read_text(),2,6)/read_text(),2,base)/' "$root/$p/execution/$tool" |cmp - "$tool"
! cmp -s "$tool" "$root/$p/execution/$tool" || exit 5
for num in 2 68;do
    mkdir "n$num"
    for f in run ic7 ic8;do ln -s "$root/mc/$gas/n$num/$f" "n$num/$f";done
done
sha256sum job.sbatch revision.txt branch.txt original.err provenance/tools/*.py tests/*.py > inputs.sha256
sha256sum "$root"/{stage,parents}.sha256 "$root/$gate"/{inputs,artifacts,raw}.sha256 "$root/$p"/{inputs,raw}.sha256 "$err" > parents.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
unset LD_LIBRARY_PATH PYTHONOPTIMIZE
export PYTHONPATH="$out/tests"
for num in 2 68;do
    /home/kjhan/miniconda3/bin/python -B "$tool" "$out/n$num" "$ref" "$gas" "$num" 7 > "n$num/audit.json"
done
cmp n2/audit.json "$root/$gate/audit.json"
test -s n68/density.npz
test -s n68/audit.json
(cd "$root";sha256sum --status -c stage.sha256 parents.sha256 "$gate"/{inputs,artifacts,raw}.sha256 "$p"/{inputs,raw}.sha256)
sha256sum --status -c parents.sha256 inputs.sha256
sha256sum inputs.sha256 parents.sha256 n2/audit.json n68/{audit.json,density.npz} > artifacts.sha256
echo STREAM_PAIR_REVERIFIED > COMPLETE
