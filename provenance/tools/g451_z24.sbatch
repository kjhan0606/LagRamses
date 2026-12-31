#!/bin/bash
#SBATCH --job-name=rar-g451-z24-test
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=2G
#SBATCH --time=00:15:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_z24_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_z24_%j.err
# One short controller after the z29 graph exists. A second waits for the measured pair.
set -Eeuo pipefail
umask 077
module purge
unset LD_LIBRARY_PATH PYTHONHOME PYTHONOPTIMIZE PYTHONPATH
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
mode=$2
[[ $rev =~ ^[a-f0-9]{40}$ && $mode =~ ^(test|arm|plan|rank-test|early|follow)$ ]]
show(){ git -C "$repo" show "$rev:$1"; }
cmp "$0" <(show provenance/tools/g451_z24.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 1073741824
out=$base/analysis/g451_z24_$SLURM_JOB_ID
ranked=false
if [[ $mode == rank-test || $mode == early || $mode == follow ]]; then
    ranked=true
    out=$base/analysis/g451_ranked_$SLURM_JOB_ID
fi
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
echo "$rev" >revision.txt
cp "$0" job.sbatch
mkdir tools
for f in g451_z24.sbatch g451_z24.py test_g451_z24.py g451_rank_epoch.py g451_writer.py g451_next.py \
         g451_resources.py g451_window.py g451_budget.py zoom_checkpoint_outlook.py \
         g451_remap_restart.py zoom_resume.py g451_resume.sbatch g451_pair_update.sbatch \
         zoom_hydro_runtime.sh;do
    show "provenance/tools/$f" >"tools/$f"
done
for f in check_grafic_zoom_reader.py check_qumond_cosmo_step.py; do show "tests/$f" >"tools/$f"; done
for script in tools/*.sbatch;do bash -n "$script";done
stage(){
    local path=provenance/results/$1 file=$2 target=$3
    show "$path/$file" >"$target"
    show "$path/grammar.sha256" | awk -v f="$file" -v t="$target" '$2==f{print $1"  "t}' |
        sha256sum --strict --status -c -
}
stage g451_l4_32_1897532 summary.json l_baseline.json
stage g451_q4_64_1897270 summary.json q_baseline.json
stage g451_l4_check_1897595 cells.json l_cells.json
stage g451_q4_check_1897349 cells.json q_cells.json
stage g451_rank_epoch_1899900 staging.json staging.json
# The new Slurm bindings must produce the original validated namelists.
checked=$base/analysis/g451_rank_epoch_1907932
grep -Fxq '2b1ca8a8aed75dbe9aab59ff796ba6ab4c5e69dc' "$checked/revision.txt"
(cd "$checked";grep -Fxq G451_RANK_STAGING_VERIFIED COMPLETE
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256 parents.sha256)
cmp staging.json "$checked/staging.json"
for f in g451_rank_epoch.py g451_writer.py g451_resume.sbatch g451_pair_update.sbatch;do
    cmp "tools/$f" "$checked/$f"
done
sha256sum "$checked"/{COMPLETE,artifacts.sha256,inputs.sha256,parents.sha256} >parents.sha256
extra=()
if $ranked; then
    for f in g451_ranked.py test_g451_ranked.py test_g451_rank_epoch.py g451_birth_conditions.py \
             ramses_snapshot_units.py g451_same.py g451_population.py g451_live_header.py peak_qpp_p3_epoch.py;do
        show "provenance/tools/$f" >"tools/$f"
    done
    for f in g451_same.py g451_population.py g451_live_header.py peak_qpp_p3_epoch.py g451_budget.py;do
        cmp "tools/$f" "$checked/$f"
    done
    mkdir -p results/g451_z39_1804886
    for m in l q;do
        cp "$checked/${m}_control.nml" results/g451_z39_1804886/
    done
    stage g451_writer_1899194 comparison.json tools/writers.json
    for i in 8 32;do stage g451_l4_check_1897595 history$i.json history$i.json;done
    for i in 16 64;do stage g451_q4_check_1897349 history$i.json history$i.json;done
    show provenance/results/g451_resources_1891397/resources.json >history.json
    show provenance/results/g451_resources_1891397/artifacts.sha256 | awk '$2=="resources.json"{print $1"  history.json"}' |
        sha256sum --strict --status -c -
    extra=(history*.json results/g451_z39_1804886/*_control.nml)
fi
sha256sum job.sbatch revision.txt tools/* *_baseline.json *_cells.json staging.json "${extra[@]}" >inputs.sha256
python=/home/kjhan/miniconda3/bin/python
export TMPDIR=$out
files=(inputs.sha256 parents.sha256 revision.txt job.sbatch)
case $mode in
    test|rank-test)
        [[ $# == 2 ]]
        for path in "$base"/runs/{g451_extend_l_1804770,g451_step621_q_1804835}; do
            (cd "$path"; sha256sum --strict --status -c artifacts.sha256
             grep -Fxq "$(sha256sum rank_0.log)" logs.sha256
             grep -E '  output_[0-9]+/info_[0-9]+[.]txt$' checkpoint.sha256 | sha256sum --strict --status -c -)
            sha256sum "$path"/{artifacts.sha256,logs.sha256,checkpoint.sha256} >>parents.sha256
        done
        "$python" -sB tools/test_g451_z24.py >tests.log
        files+=(tests.log checks.json rss.psv)
        result=G451_Z24_TEST_VERIFIED
        if $ranked;then
            "$python" -sB tools/test_g451_ranked.py >>tests.log
            files+=(ranked.json)
            result=G451_RANKED_TEST_VERIFIED
        fi ;;
    early|follow)
        [[ $# == 3 && $3 =~ ^[1-9][0-9]*$ ]]
        "$python" -sB tools/g451_ranked.py "$rev" "$mode" "$3" | tee submission.log
        files+=(graph.json children.jsonl submission.log rss.psv plan.json l/effective.nml q/effective.nml)
        result=G451_RANKED_${mode^^}_SUBMITTED ;;
    arm|plan)
        [[ $# == 3 && $3 =~ ^[1-9][0-9]*$ ]]
        "$python" -sB tools/g451_z24.py "$rev" "$mode" "$3" | tee submission.log
        files+=(graph.json children.jsonl submission.log)
        result=G451_Z24_ARMED
        if [[ $mode == plan ]];then
            files+=(rss.psv plan.json l/effective.nml q/effective.nml)
            result=G451_Z24_SUBMITTED
        fi ;;
esac
sha256sum --strict --status -c inputs.sha256 parents.sha256
sha256sum "${files[@]}" >artifacts.sha256
echo "$result" >COMPLETE
