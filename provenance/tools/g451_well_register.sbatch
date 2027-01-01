#!/bin/bash
#SBATCH --job-name=rar-g451-wells-register
#SBATCH --partition=normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --nice=100
#SBATCH --kill-on-invalid-dep=yes
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_well_register_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_well_register_%j.err
set -Eeuo pipefail
umask 077
module purge
module load python/3.11
unset LD_LIBRARY_PATH PYTHONOPTIMIZE PYTHONHOME PYTHONPATH
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1 parent=$2 high=$3
id=$SLURM_JOB_ID
[[ $# == 3 && $rev =~ ^[a-f0-9]{40}$ && $parent =~ ^[1-9][0-9]*$ && $high =~ ^[1-9][0-9]*$ ]]
[[ $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 1 && $parent != "$id" ]]
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g451_well_register.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
prior=$base/analysis/g451_wells_epoch_1920312
(cd "$prior"
 test ! -e FAILED
 grep -Fxq 'G451_WELLS_VERIFIED epoch' COMPLETE
 grep -Fxq '01280c31fab71d246c9055e451c5dab866d49df8' revision.txt
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
out=$base/analysis/g451_well_register_$id
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
printf '%s\n' "$parent" "$high" >jobs.txt
for name in g451_well_register g451_first_rar_observer g451_l13_history g451_z49_registration; do
    show "$name.py" >"$name.py"
done
resolve(){ /home/kjhan/miniconda3/bin/python -sB g451_well_register.py "$@"; }
resolve resolve "$base/analysis" "$parent" "$high" >action.txt
read -r action next plan <action.txt
products=()
if [[ $action != review ]]; then
    sacct -XnP -j "$next" -o JobID,JobName%72,State,ExitCode >child.psv
    deps=$(resolve dependency "$next" "$action" "$id" <child.psv)
    args=(--dependency="afterok:$deps" --chdir="$out")
    case "$action" in
        measure)
            show g451_well_resolution.sbatch >measure.sbatch
            products+=(measure.sbatch)
            args+=(--job-name=rar-g451-wells-z71 "$out/measure.sbatch" "$rev" z71 "$next" 1920312)
            ;;
        follow)
            args+=("$out/job.sbatch" "$rev" "$next" "$plan")
            ;;
        *) exit 2 ;;
    esac
    sbatch --test-only "${args[@]}" >check.txt 2>&1
    claim=$base/analysis/g451_well_${action}_1920312_$next
    mkdir "$claim"
    echo "$id" >"$claim/registrar"
    receipt=$(sbatch --parsable "${args[@]}" 2>submit.err)
    child=${receipt%%;*}
    [[ $child =~ ^[1-9][0-9]*$ ]]
    echo "$child" >child.txt
    cp child.txt "$claim/"
    products+=(child.psv check.txt submit.err child.txt)
fi
sha256sum job.sbatch revision.txt jobs.txt *.py observed.json action.txt "${products[@]}" >artifacts.sha256
echo "G451_WELL_REGISTRATION_VERIFIED $action" >COMPLETE
