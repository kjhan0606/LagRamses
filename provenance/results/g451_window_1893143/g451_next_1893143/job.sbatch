#!/bin/bash
#SBATCH --job-name=rar-g451-next
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:15:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_next_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_next_%j.err
set -Eeuo pipefail
umask 077
module purge
unset LD_LIBRARY_PATH PYTHONHOME PYTHONOPTIMIZE PYTHONPATH
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
mode=$2
[[ $rev =~ ^[0-9a-f]{40}$ && ( $mode == test || $mode == direct || $mode == split ) ]]
show(){ git -C "$repo" show "$rev:$1"; }
cmp "$0" <(show provenance/tools/g451_next.sbatch)
out=$base/analysis/g451_next_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
mkdir -p tools results/g451_z39_1804886
for f in g451_next.py test_g451_next.py g451_resources.py g451_window.py g451_budget.py zoom_checkpoint_outlook.py g451_remap_restart.py zoom_resume.py \
         g451_resume.sbatch g451_pair_update.sbatch zoom_hydro_runtime.sh; do
    show "provenance/tools/$f" >"tools/$f"
done
for f in check_grafic_zoom_reader.py check_qumond_cosmo_step.py; do show "tests/$f" >"tools/$f"; done
for m in q l; do
    f=results/g451_z39_1804886/${m}_control.nml
    show "provenance/$f" >"$f"
    show provenance/results/g451_z39_1804886/grammar_artifacts.sha256 |
        awk -v model="$m" -v f="$f" '$2==model"/z39/effective.nml"{print $1"  "f}' |
        sha256sum --strict --status -c -
done
for f in tools/*.sbatch; do bash -n "$f"; done
show provenance/results/g451_resources_1891397/resources.json >history.json
show provenance/results/g451_resources_1891397/rss.psv >rss.psv
show provenance/results/g451_resources_1891397/artifacts.sha256 |grep -E '  (resources.json|rss.psv)$' |
    sed 's/  resources.json$/  history.json/' |sha256sum --strict --status -c -
sha256sum revision.txt job.sbatch tools/* results/*/* history.json rss.psv >inputs.sha256
export TMPDIR=$out
python=/home/kjhan/miniconda3/bin/python
"$python" -sB tools/test_g451_next.py -v >tests.log 2>&1
sha256sum --strict --status -c inputs.sha256
if [[ $mode == test ]]; then
    sha256sum inputs.sha256 job.sbatch revision.txt tests.log >artifacts.sha256
    echo G451_NEXT_TEST_VERIFIED >COMPLETE
    exit 0
fi
[[ $# == 3 && $3 =~ ^[0-9]+$ ]]
verify(){
    local path=$1 marker=$2 pin=$3
    shift 3
    (cd "$path"; test ! -e FAILED
     grep -Fxq "$marker" COMPLETE; grep -Fxq "$pin" revision.txt
     sha256sum --strict --status -c artifacts.sha256 "$@")
    sha256sum "$path"/{COMPLETE,revision.txt,artifacts.sha256} >>parents.sha256
}
verify "$base/analysis/g451_next_$3" G451_NEXT_TEST_VERIFIED "$rev" inputs.sha256
extra=()
if [[ $mode == split ]]; then
    # Do not retry failures in the parent simulations, physics, storage,
    # script verification or sbatch itself. A normal submission is a no-op.
    pin=f19744198dd88a4d34da43ad6fed202bb8963c97
    direct=$base/analysis/g451_next_1892584
    grep -Fxq "$pin" "$direct/revision.txt"
    cmp "$direct/job.sbatch" <(git -C "$repo" show "$pin:provenance/tools/g451_next.sbatch")
    sacct -XnP -j 1892584 -o JobID,State,ExitCode >outcome.psv
    action=$(PYTHONPATH="$out/tools" "$python" -sB -c '
from pathlib import Path
import sys
from g451_window import check_direct
print(check_direct(Path("outcome.psv").read_text(),Path(sys.argv[1]).read_text()))' "$base/logs/g451_next_1892584.err")
    if [[ $action == skip ]]; then
        verify "$direct" G451_NEXT_SUBMITTED "$pin" inputs.sha256
        sha256sum job.sbatch revision.txt inputs.sha256 parents.sha256 tests.log outcome.psv >artifacts.sha256
        echo G451_DIRECT_ALREADY_SUBMITTED >COMPLETE
        exit 0
    fi
    [[ $action == split && -s $direct/FAILED && ! -e $direct/COMPLETE && ! -e $direct/plan.json ]]
    [[ ! -e $base/analysis/g451_direct_1804893_1804895 ]]
    (cd "$direct"; sha256sum --strict --status -c inputs.sha256 parents.sha256)
    sha256sum "$direct"/{inputs.sha256,parents.sha256,FAILED} "$base/logs/g451_next_1892584.err" >>parents.sha256
    extra=(outcome.psv mid/effective.nml mid/policy.json)
fi
verify "$base/analysis/g451_budget_1890337" 'G451_BUDGET_VERIFIED z29' 21d70f87141af41f4c6a95174bc0bbc7f9aaea6b parents.sha256
verify "$base/analysis/g451_resources_1891436" 'G451_RESOURCES_VERIFIED z39' f737f28f90e6cdda5fcc94e53a7efeffb4972677 parents.sha256
verify "$base/analysis/zoom_mass_history_1804899" 'g451_z39 MASS_HISTORY_VERIFIED' 373f3af0b58b53e12c1d1f1798fe1d5dcd369a7c parents.sha256
verify "$base/analysis/g451_pair_update_1890199" 'G451_PAIR_VERIFIED z39' e28956da4f30630836f4ca9cbc3857fec9f096e6 sources.sha256
for m in q l; do
    id=1804893
    if [[ $m == l ]]; then id=1804895; fi
    verify "$base/runs/g451_z39_${m}_$id" "G451_Z39_VERIFIED $m" 0f94734c98e34b804c43d216366280fd8039a6d2 \
        inputs.sha256 checkpoint.sha256 logs.sha256
done
verify "$base/builds/peak_delta_build_1804913" DELTA_BUILD_VERIFIED e4532378abb3bf406c91f917555967034d1e86bf inputs.sha256
sha256sum --strict --status -c inputs.sha256 parents.sha256
"$python" -sB tools/g451_next.py "$rev" "$mode" |tee submission.log
sha256sum --strict --status -c inputs.sha256 parents.sha256
sha256sum job.sbatch revision.txt inputs.sha256 parents.sha256 tests.log submission.log plan.json \
    children.jsonl {q,l}/{effective.nml,policy.json} "${extra[@]}" >artifacts.sha256
echo G451_NEXT_SUBMITTED >COMPLETE
