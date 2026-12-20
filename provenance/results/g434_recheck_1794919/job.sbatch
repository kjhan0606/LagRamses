#!/bin/bash
#SBATCH --job-name=rar-g434-recheck
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_recheck_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_recheck_%j.err
# Reapply missing end checks to exactly two archived Slurm submissions.
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
case "$2" in
    replay)
        root=$base/runs/g434_qwork_CnHthPSQ
        old=7bbf4588f078b7253cfc67562abbb87ff8fcd96f
        id=1794357 nodes=3 task=g434_qwork
        manifest=68ec52acad80a7c5dc5ed01206e70ad15625ac3a8f40a28fab761c597717349b ;;
    half)
        root=$base/runs/g434_q279_half_p6G6pWrj
        old=a17868540a56f55a0cd86bdbfc5972be9c0baab5
        id=1794328 nodes=1 task=g434_q279_half
        manifest=394a9430f2c95a74226df29903bbcb926120f52a5434541b2c262408108ca5c6 ;;
    *) exit 2 ;;
esac
[[ $rev =~ ^[a-f0-9]{40}$ ]]
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g434_recheck.sbatch")
out=$base/analysis/g434_recheck_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 1073741824
echo "Read-only $2 diagnosis of $id. No new simulation or dump. Allow 1 GiB." >policy.txt
cp "$0" job.sbatch
echo "$rev" >revision.txt
grep -Fxq "$id" "$root/job_id"
grep -Fxq "$old" "$root/revision.txt"
cmp "$root/job.sbatch" <(git -C "$repo" show "$old:provenance/tools/$task.sbatch")
cmp "$root/verify.py" <(git -C "$repo" show "$old:provenance/tools/$task.py")
(
    cd "$root"
    shopt -s nullglob
    export LC_ALL=C
    entries=(output_* backup_*)
    test "${entries[*]}" = 'output_00006 output_policy.txt'
    test -f output_policy.txt && test ! -L output_policy.txt
    for f in COMPLETE data_00006.h5; do
        test "$(realpath output_00006/$f)" = "$base/runs/qumond_g434_sources_1765640/output_00006/$f"
    done
    links=(output_00006/*)
    test "${#links[@]}" = 2
    test "$(stat -c %s -- * tests/* provenance/tools/* output_00006/* | awk '{s+=$1}END{printf "%.0f\n",s}')" -lt 4294967296
    echo "$manifest  inputs.sha256" |sha256sum --strict --status -c -
    sha256sum --strict --status -c inputs.sha256
)
sha256sum "$root"/{inputs.sha256,job_id,launcher.log,rank_*.log} >sources.sha256
cp "$root"/{rank_*.log,launcher.log,verify.py,reference.json,check.py,failure.json} .
awk '/^MPI rank / {print $3,$5}' rank_*.log | sort -n > placement.txt
diff -u <(seq 0 15) <(cut -d ' ' -f1 placement.txt)
test "$(awk '{print $2}' placement.txt|sort -u|wc -l)" -eq "$nodes"
git -C "$repo" show "$old:provenance/tools/astra_check_cooling_logs.sh" | bash -s -- . 16
py=/home/kjhan/miniconda3/bin/python
unset LD_LIBRARY_PATH PYTHONHOME PYTHONPATH
if [[ $2 == replay ]];then
    echo "16d9b415b4b76b14e6cabda5eecf74baf478fd8da6bb00ca148a9418d80da352  rank_1.log" |sha256sum --strict --status -c -
    sha256sum "$root/application_exit.txt" >>sources.sha256
    grep -Fxq 137 "$root/application_exit.txt"
    "$py" -IsB verify.py 137 >diagnosis.txt
    git -C "$repo" show "$rev:provenance/tools/g434_energy_balance.py" >balance.py
    "$py" -IsB balance.py
    outputs=(observed.json diagnosis.txt balance.py balance.json)
else
    if grep -Eiq 'ERROR:|FATAL:|NaN/Inf detected|failed to converge|did not converge|composite .*failed|nonpositive raw|neg(_cells)?= *[1-9]' rank_*.log;then exit 1;fi
    if grep -Eiq 'error:|killed|abort|failed|exited with exit code' launcher.log;then exit 1;fi
    git -C "$repo" archive adb3e0b9 -- tests/{check_grafic_zoom_reader,check_qumond_cosmo_step}.py provenance/tools/qumond_g434_sources.py | tar xf -
    for f in tests/*.py provenance/tools/*.py;do cmp "$root/$f" "$f";done
    PYTHONPATH="$out/tests" "$py" -Bs provenance/tools/qumond_g434_sources.py audit rank_0.log \
        --adaptive --expected-steps 8 --timestep-cap 0.0425 --resume-from reference.json >summary.json
    "$py" -IsB verify.py
    outputs=(summary.json recovery.json)
fi
sha256sum --strict --status -c sources.sha256
sha256sum job.sbatch revision.txt policy.txt sources.sha256 placement.txt "${outputs[@]}" >artifacts.sha256
echo "G434_DIAGNOSTIC_ONLY_${2}_$id" >COMPLETE
