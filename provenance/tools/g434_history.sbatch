#!/bin/bash
#SBATCH --job-name=rar-g434-history
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=2G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_history_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_history_%j.err
set -Eeuo pipefail
umask 077
module purge
module load python/3.11
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g434_history.sbatch)
d=$base/analysis/g434_history_$SLURM_JOB_ID
mkdir "$d"
cd "$d"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "Existing IC fields and MPI logs only. Zero dumps or backups." >policy.txt
show tools/g434_qhistory.py >audit.py
sha256sum job.sbatch revision.txt policy.txt audit.py >inputs.sha256
for id in 1764143 1764313 1764616 1765622 1765639 1765503 1766352 1774968; do
    src=$base/runs/qumond_g434_sources_$id
    (cd "$src"
     case "$id" in
         1765503|1766352|1774968) grep -Fxq G434_NEWTON_GRAVITY_CONTROL_VERIFIED COMPLETE ;;
         *) grep -Fxq G434_QUMOND_ADAPTIVE_CHECKPOINT_VERIFIED COMPLETE ;;
     esac
     sha256sum --strict --status -c artifacts.sha256
     test "$(grep -Ec '  rank_[0-9]+.log$' artifacts.sha256)" = 16
     grep -E '  (effective.nml|parents.sha256|ramses_final3d)$' inputs.sha256 > "$d/$id.sha256"
     test "$(wc -l < "$d/$id.sha256")" = 3
     sha256sum --strict --status -c "$d/$id.sha256"
     grep -Fxq 'e2aaca51c3b2d275f1e99617ce53e96099bf045060550e9f5946583a504b8286  ramses_final3d' inputs.sha256
     if [[ $id == 1764143 || $id == 1765503 ]]; then
         sha256sum ic{8..12}/ic_{deltab,velbx,velby,velbz,refmap,pvar_00001,pvar_00002,pvar_00003,pvar_00013} >"$d/ic_$id.sha256"
     fi)
    sha256sum "$src"/{artifacts.sha256,inputs.sha256,checkpoint.sha256} >> inputs.sha256
    sed -E '/^ *(aout|foutput|informat|nrestart|nstepmax|use_mond)=/d' "$src/effective.nml" > "$id.nml"
    if [[ $id != 1764143 ]];then diff -u 1764143.nml "$id.nml";fi
done
cmp ic_1764143.sha256 ic_1765503.sha256
python3 -IsB audit.py "$base/runs" >q.log
cmp history.json <(show results/g434_qhistory_1792599/history.json)
mv history.json qumond.json
python3 -IsB audit.py "$base/runs" --newton
mv history.json newton.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 revision.txt job.sbatch policy.txt audit.py ic_*.sha256 qumond.json newton.json >artifacts.sha256
echo G434_BOTH_HISTORIES_VERIFIED >COMPLETE
