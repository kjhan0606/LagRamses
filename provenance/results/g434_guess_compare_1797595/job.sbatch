#!/bin/bash
#SBATCH --job-name=rar-g434-compare
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_guess_compare_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_guess_compare_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
mode=$2
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:$1"; }
cmp "$0" <(show provenance/tools/g434_guess_compare.sbatch)
root=$base/analysis/g434_guess_compare_$SLURM_JOB_ID
mkdir "$root";cd "$root"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
show provenance/tools/g434_guess_compare.py >audit.py
test "$(df -Pk .|awk 'NR==2{print $4}')" -gt 1048576
echo 'Read-only log comparison, no simulations, dumps or backups. Budget 32 MiB.' >policy.txt
audit=$base/analysis/g434_patch_audit_1797421
cold=$base/runs/g434_q279_expansion_zhyAOKBn
cmp "$audit/artifacts.sha256" <(show provenance/results/g434_patch_audit_1797421/artifacts.sha256)
(cd "$audit";grep -Fxq 'G434_POST_REGRID_AUDIT_VERIFIED expansion 1796115' COMPLETE
 sha256sum --strict --status -c artifacts.sha256 sources.sha256 inputs.sha256)
files=("$audit"/{artifacts,sources}.sha256)
case "$mode" in
    control) candidate=control ;;
    comparison)
        candidate=/gpfs/kjhan/RAR_QUMOND/runs/g434_q279_expansion_2I00OCZw
        (cd "$candidate"
         grep -Fxq 1797575 job_id
         grep -Fxq bcababdfe6c446cb0b1a2749f2c0ff19b5a36f37 revision.txt
         grep -Fxq G434_EXPANSION_GUESS_DIAGNOSTIC_ONLY COMPLETE
         grep -Fxq RAR_QUMOND_REGRID_GUESS=1 gravity.env
         cmp effective.nml "$audit/effective.nml"
         cmp ramses_final3d "$base/builds/g434_guess_1797569/ramses_final3d"
         sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
        files+=("$candidate"/{inputs,artifacts}.sha256) ;;
    *) exit 2 ;;
esac
sha256sum job.sbatch revision.txt audit.py policy.txt "${files[@]}" >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB audit.py "$audit" "$cold" "$candidate" >comparison.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt audit.py policy.txt inputs.sha256 comparison.json >artifacts.sha256
echo "G434_LOG_${mode^^}_MEASURED" >COMPLETE
