#!/bin/bash
#SBATCH --job-name=rar-dwarf-followup
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_followup_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_followup_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show dwarf_followup.sbatch)
route=$base/dwarf_catalog_recovery_1779601
root=$base/dwarf_followup_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
(cd "$route";sha256sum --strict --status -c artifacts.sha256)
sha256sum "$route"/{artifacts.sha256,COMPLETE} >inputs.sha256
if grep -Fxq DWARF_CATALOG_RECOVERY_NOT_NEEDED "$route/COMPLETE"; then
    echo "Original screen 1779023 has geometry 1794441 and gas 1794716." >decision.txt
    sha256sum job.sbatch revision.txt decision.txt inputs.sha256 >artifacts.sha256
    echo DWARF_ORIGINAL_FOLLOWUP_UNCHANGED >COMPLETE
    exit 0
fi
grep -Fxq DWARF_CATALOG_RECOVERY_SUBMITTED "$route/COMPLETE"
grep -Fxq 1779601 "$base/dwarf_catalog_recovery_lock_1779513/router_job.txt"
grep -Eq '^[0-9a-f]{64}  submitted.tsv$' "$route/artifacts.sha256"
cp "$route/submitted.tsv" upstream.tsv
validate(){
    awk -F '\t' 'BEGIN {split("catalog trace links pair regions aperture screen",keys," ")}
        NF!=2 || $1!=keys[NR] || $2!~/^[1-9][0-9]*$/ || used[$2]++ || $2<=1779601 {bad=1}
        END{exit(bad || NR!=7)}' "$1"
}
validate upstream.tsv
mapfile -t ids < <(cut -f2 upstream.tsv)
for name in dwarf_gas dwarf_plan; do show "$name.sbatch" >"$name.sbatch";done
mkdir "$base/dwarf_followup_lock_1779601"
echo "$SLURM_JOB_ID" >"$base/dwarf_followup_lock_1779601/owner.txt"
follow(){
    local label=$1 id
    shift
    id=$(sbatch --parsable --kill-on-invalid-dep=yes --dependency="afterok:${ids[6]}" "$label.sbatch" "$rev" 512 "${ids[6]}" "$@")
    [[ $id =~ ^[0-9]+$ ]]
    printf '%s\t%s\n' "$label" "$id" >>submitted.tsv
}
follow dwarf_gas "${ids[1]}"
follow dwarf_plan "${ids[4]}" "${ids[5]}"
sha256sum *.sbatch revision.txt upstream.tsv inputs.sha256 submitted.tsv >artifacts.sha256
echo DWARF_RECOVERY_FOLLOWUP_SUBMITTED >COMPLETE
