#!/bin/bash
#SBATCH --job-name=rar-g451-forward
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=5G
#SBATCH --time=00:30:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_forward_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_forward_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ && $SLURM_NTASKS == 1 ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g451_forward.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
out=$base/analysis/g451_forward_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
mkdir tools
for name in g451_forward g451_l13_history g451_rank_epoch g451_writer g451_live_header g451_population g451_same \
    g451_z24 g451_next g451_window g451_ranked g451_resources g451_budget g451_remap_restart \
    peak_qpp_p3_epoch zoom_checkpoint_outlook zoom_resume g451_rotation_extent ramses_snapshot_units;do
    show "tools/$name.py" >"tools/$name.py"
done
for f in g451_forward.sbatch g451_epoch_chain.sbatch g451_resume.sbatch g451_pair_update.sbatch g451_rar_epoch.sbatch \
    g451_resolution.sbatch zoom_hydro_runtime.sh;do
    show "tools/$f" >"tools/$f"
done
stage(){
    local parent=$1 name=$2 target=$3 manifest=$4
    show "results/$parent/$name" >"$target"
    show "results/$parent/$manifest" |awk -v f="$name" -v t="$target" '$2==f{print $1 "  " t}' |
        sha256sum --strict --status -c -
}
stage g451_l4_32_1897532 summary.json l_baseline.json grammar.sha256
stage g451_q4_64_1897270 summary.json q_baseline.json grammar.sha256
for n in 8 32;do stage g451_l4_check_1897595 history$n.json history$n.json grammar.sha256;done
stage g451_resources_1891397 resources.json old_resources.json artifacts.sha256
for f in check_qumond_cosmo_step check_grafic_zoom_reader;do
    git -C "$repo" show "$rev:tests/$f.py" >"tools/$f.py"
done
module purge
unset PYTHONHOME PYTHONOPTIMIZE PYTHONPATH LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
if [[ $2 == test ]];then
    [[ $# == 2 ]]
    for f in test_g451_forward test_g451_rank_epoch g451_z39_q64 zoom_rank_replay \
        g451_birth_conditions ramses_snapshot_units zoom_epoch;do
        show "tools/$f.py" >"tools/$f.py"
    done
    stage g451_writer_1899194 comparison.json tools/writers.json grammar.sha256
    for m in l q;do
        if [[ $m == l ]];then parent=$base/runs/g451_z39_l_1804895;else parent=$base/runs/g451_z39_q_1907888;fi
        (cd "$parent";grep -F '  effective.nml' inputs.sha256|sha256sum --strict --status -c -)
        cp "$parent/effective.nml" "$m"_control.nml
    done
    sacct -P --units=K -j 1804770,1895771,1897531,1897532,1897269,1897270 -o \
        JobID,JobIDRaw,State,ExitCode,ElapsedRaw,AllocCPUS,NTasks,MaxRSS,ReqMem >rss_test.psv
    sha256sum job.sbatch revision.txt tools/* *_baseline.json history*.json old_resources.json \
        *_control.nml rss_test.psv >inputs.sha256
    /home/kjhan/miniconda3/bin/python -sB tools/test_g451_forward.py >tests.txt
    sha256sum --strict --status -c inputs.sha256
    sha256sum job.sbatch revision.txt inputs.sha256 test.json tests.txt >artifacts.sha256
    echo G451_FORWARD_TEST_VERIFIED >COMPLETE
    exit 0
fi
sha256sum job.sbatch revision.txt tools/* *_baseline.json history*.json old_resources.json >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB tools/g451_forward.py "$@"
sha256sum --strict --status -c inputs.sha256 parents.sha256
artifacts=(job.sbatch revision.txt inputs.sha256 parents.sha256)
if [[ -s rotation_review.json ]]; then artifacts+=(rotation_review.json); fi
if [[ -s jobs.json ]]; then
    artifacts+=(rss.psv plan.json jobs.json children.jsonl {l,q}/effective.nml)
    [[ $2 != 0 ]]
    marker=G451_FORWARD_SUBMITTED
else
    test -s rotation_review.json
    marker=G451_FORWARD_ROTATION_REVIEW
    if [[ $2 == 0 ]]; then marker=G451_FORWARD_PRESENT_REVIEW; fi
fi
sha256sum "${artifacts[@]}" >artifacts.sha256
echo "$marker" >COMPLETE
