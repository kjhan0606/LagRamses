#!/bin/bash
#SBATCH --job-name=rar-g434-patch-audit
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=3G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_patch_audit_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_patch_audit_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
mode=$2
steps=4
failure='assert fine == cooling'
reject='assert transport == cooling'
supplement=()
[[ $rev =~ ^[a-f0-9]{40}$ ]]
case "$mode" in
 patch) id=1795469;name=g434_q279_patch_h8jv7AnT
        pin=b552c0e994c8422705d16f31af3b99a67d377687 ;;
 patchmc) id=1795701;name=g434_q279_patchmc_Jl2GXHBx
          pin=c0b913832ad7b86fb8fbb160369b47fd935282cf ;;
 expansion) id=1796115;name=g434_q279_expansion_zhyAOKBn
          pin=844c184a5d97326acb0d000fe32ae4bcb0a62624
          steps=8
          failure='assert result["regrids"][0][3] - baseline == 7*marked'
          reject='assert 8*count-after.get' ;;
 *) exit 2 ;;
esac
src=$base/runs/$name
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g434_patch_audit.sbatch)
out=$base/analysis/g434_patch_audit_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'touch FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 1073741824
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "Recheck $id after regridding. Read-only logs. No new dumps, backup or evolution. Budget 1 GiB." >policy.txt
(cd "$src"
 grep -Fxq "$id" job_id
 grep -Fxq "$pin" revision.txt
 cmp job.sbatch <(git -C "$repo" show "$pin:provenance/tools/g434_q279_half.sbatch")
 cmp patch.py <(git -C "$repo" show "$pin:provenance/tools/g434_patch.py")
 test -f FAILED && test ! -e COMPLETE || exit 1
 grep -Fq 'Run completed' rank_0.log
 test -s summary.json
 test -s recovery.json
 sha256sum --strict --status -c inputs.sha256
 test "$(echo output_*)" = output_00006
 test -L output_00006/data_00006.h5
 test -z "$(compgen -G 'backup_*' || true)"
 sha256sum "$src"/{rank_*.log,job.sbatch,job_id,revision.txt,FAILED,summary.json,recovery.json,inputs.sha256} >"$out/sources.sha256")
cp "$base/logs/g434_q279_${mode}_$id.err" original.err
grep -Fq "$failure" original.err
for rank in {0..15};do ln -s "$src/rank_$rank.log" .;done
cp "$src"/{g434_qwork.py,verify.py,reference.json,check.py,minmod.json,failure.json,effective.nml,response.csv,placement.txt,dump_policy.txt} .
if [[ $mode == patchmc ]];then cp "$src/epochs.json" .;fi
if [[ $mode == expansion ]];then
    cp "$src/centers_276.csv" .
        baseline=$base/runs/g434_q279_minmod_SlWRncMP
        cmp "$baseline/artifacts.sha256" <(git -C "$repo" show "$rev:provenance/results/g434_q279_minmod_1794932/artifacts.sha256")
        (cd "$baseline"; grep -Fxq G434_Q279_MINMOD_DIAGNOSTIC_ONLY COMPLETE; sha256sum --strict --status -c artifacts.sha256)
        cmp minmod.json "$baseline/summary.json"
        cp "$baseline/rank_0.log" minmod.log
        cp "$baseline/recovery.json" minmod_recovery.json
    supplement=(minmod.log minmod_recovery.json centers_276.csv)
fi
cp "$src/patch.py" old.py
mkdir tests
cp "$src"/tests/*.py tests/
cp "$src/provenance/tools/qumond_g434_sources.py" .
show tools/g434_patch.py >audit.py
show tools/astra_check_cooling_logs.sh | bash -s -- . 16
if grep -Eiq 'ERROR:|FATAL:|NaN/Inf detected|failed to converge|did not converge|composite .*failed|nonpositive raw|neg(_cells)?= *[1-9]' rank_*.log;then exit 1;fi
py=/home/kjhan/miniconda3/bin/python
PYTHONPATH="$out/tests" "$py" -Bs qumond_g434_sources.py audit rank_0.log --adaptive --expected-steps "$steps" --timestep-cap .085 --resume-from reference.json >summary.json
cmp summary.json "$src/summary.json"
"$py" -IsB verify.py "$mode"
cmp recovery.json "$src/recovery.json"
if "$py" -IsB old.py "$mode" 2>reproduced.err;then exit 1;fi
grep -Fq "$failure" reproduced.err
"$py" -IsB audit.py "$mode"
# Move one update from L12 to L13 without changing the total.
# Check the per-level counts even when the global total still agrees.
mkdir perturbed
(
 cd perturbed
 ln -s ../tests tests
 for f in "${supplement[@]}";do ln -s "../$f" .;done
 for f in ../rank_*.log ../{minmod,summary,epochs}.json ../response.csv ../check.py ../g434_qwork.py;do
     if test -f "$f";then ln -s "$f" .;fi
 done
 "$py" -IsB - <<'PY'
import json
from pathlib import Path
data = json.loads(Path('../recovery.json').read_text())
levels = data['cooling']['276']
levels['12']['leaf_updates'] -= 1
levels['13']['leaf_updates'] += 1
Path('recovery.json').write_text(json.dumps(data))
PY
 if "$py" -IsB ../audit.py "$mode" 2>../rejected.err;then exit 1;fi
 grep -Fq "$reject" ../rejected.err
)
sha256sum --strict --status -c sources.sha256
sha256sum "${supplement[@]}" *.py tests/*.py *.json *.csv effective.nml >inputs.sha256
sha256sum job.sbatch policy.txt revision.txt inputs.sha256 sources.sha256 original.err reproduced.err rejected.err audit.py patch.json recovery.json summary.json effective.nml >artifacts.sha256
echo "G434_POST_REGRID_AUDIT_VERIFIED $mode $id" >COMPLETE
