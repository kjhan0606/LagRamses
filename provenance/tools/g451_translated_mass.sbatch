#!/bin/bash
#SBATCH --job-name=rar-g451-translate49
#SBATCH --partition=debug,normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=3G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_translated_mass_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_translated_mass_%j.err
set -Eeuo pipefail
umask 077
module purge
unset PYTHONHOME PYTHONPATH PYTHONOPTIMIZE LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
[[ ( $# == 1 || $# == 2 ) && $1 =~ ^[0-9a-f]{40}$ && $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 2 ]]
rev=$1
stage=${2:-step621}
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g451_translated_mass.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
out=$base/analysis/g451_translated_mass_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "Read verified G451 $stage gas and AMR. No evolution, snapshots or backups." >policy.txt
for name in g451_translated_mass test_g451_translated_mass g451_tracer \
            g451_region_history ramses_snapshot_units zoom_inner_spin zoom_paired_ages \
            lcdm_g434_trace_density lcdm_g205_spatial_refinement_z49; do
    show "tools/$name.py" >"$name.py"
done

origin=g451_tracer_1891778
ref=g451_pair_update_1890162
case "$stage" in
    step621)
        prev=$base/analysis/$ref
        cmp "$prev/artifacts.sha256" <(show "results/$ref/artifacts.sha256")
        l=$base/runs/g451_step621_l_1804836
        q=$base/runs/g451_step621_q_1804835
        tail=output_00004/data_00004.h5
        ;;
    z39)
        prev=$base/analysis/g451_pair_update_1923299
        pin=e7331a8325078fe6eef3141507d146ec789888ad
        grep -Fxq "$pin" "$prev/revision.txt"
        cmp "$prev/job.sbatch" <(git -C "$repo" show "$pin:provenance/tools/g451_pair_update.sbatch")
        l=$base/runs/g451_z39_l_1913267
        q=$base/runs/g451_z39_q_1910324
        tail=output_00005/data_00005.h5
        ;;
    *) exit 2 ;;
esac
(
    cd "$prev"
    test ! -e FAILED
    grep -Fxq "G451_PAIR_VERIFIED $stage" COMPLETE
    for f in job.sbatch revision.txt snapshots.txt sample.csv.gz sources.sha256; do
        grep -Fxq "$(sha256sum "$f")" artifacts.sha256
    done
    sha256sum --strict --status -c artifacts.sha256
)
cp "$prev"/{sample.csv.gz,snapshots.txt,history.csv,membership.csv,origins.csv.gz} .
cp "$prev/sources.sha256" parents.sha256
cmp "$prev/sources.sha256" parents.sha256
show "results/$origin/history.json" >history.json
{
    show "results/$origin/artifacts.sha256" | awk '$2=="history.json"'
    awk '$2=="sample.csv.gz" || $2=="snapshots.txt"' "$prev/artifacts.sha256"
    show "results/$ref/inputs.sha256" | awk '$2=="history.csv" || $2=="membership.csv" || $2=="origins.csv.gz"'
} >references.sha256
[[ $(wc -l <references.sha256) == 6 ]]
sha256sum --strict --status -c references.sha256
grep -Fxq "$stage $l/$tail $q/$tail" snapshots.txt
sha256sum --strict --status -c parents.sha256
verify_parent(){
    (
        cd "$2"
        test ! -e FAILED
        grep -Fxq "G451_${stage^^}_VERIFIED $1" COMPLETE
        grep -Fxq "$(sha256sum "$2/checkpoint.sha256")" "$out/parents.sha256"
        test ! -L "$tail"
        awk -v f="$tail" '$2==f {n++} END {exit n!=1}' checkpoint.sha256
        sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256
    )
}
verify_parent l "$l" &
lp=$!
verify_parent q "$q" &
qp=$!
status=0
wait "$lp" || status=$?
wait "$qp" || status=$?
(( status == 0 ))
sha256sum job.sbatch revision.txt policy.txt references.sha256 parents.sha256 *.py >inputs.sha256
py=/home/kjhan/miniconda3/bin/python
"$py" -sB test_g451_translated_mass.py -v >tests.log 2>&1
"$py" -sB g451_translated_mass.py
sha256sum --strict --status -c inputs.sha256 references.sha256 parents.sha256
sha256sum job.sbatch revision.txt policy.txt inputs.sha256 references.sha256 parents.sha256 tests.log \
          cells.csv.gz result.json >artifacts.sha256
echo "G451_TRANSLATED_MASS_VERIFIED $stage" >COMPLETE
