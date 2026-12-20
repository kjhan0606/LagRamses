#!/bin/bash
#SBATCH --job-name=rar-g434-qhistory
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_qhistory_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_qhistory_%j.err
set -Eeuo pipefail
umask 077
module purge
module load python/3.11
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g434_qhistory.sbatch")
d=$base/analysis/g434_qhistory_$SLURM_JOB_ID
mkdir "$d";cd "$d"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" show "$rev:provenance/tools/g434_qhistory.py" > audit.py
sha256sum job.sbatch revision.txt audit.py > inputs.sha256
for id in 1764143 1764313 1764616 1765622 1765639;do
    src=$base/runs/qumond_g434_sources_$id
    (cd "$src"
     grep -Fxq G434_QUMOND_ADAPTIVE_CHECKPOINT_VERIFIED COMPLETE
     sha256sum --strict --status -c artifacts.sha256
     test "$(grep -Ec '  rank_[0-9]+.log$' artifacts.sha256)" = 16
     grep -E '  (effective.nml|parents.sha256|ramses_final3d)$' inputs.sha256 > "$d/$id.sha256"
     test "$(wc -l < "$d/$id.sha256")" = 3
     sha256sum --strict --status -c "$d/$id.sha256"
     grep -Fxq 'e2aaca51c3b2d275f1e99617ce53e96099bf045060550e9f5946583a504b8286  ramses_final3d' inputs.sha256
     grep -aFq 'godunov+sync' ramses_final3d)
    sha256sum "$src"/{artifacts.sha256,inputs.sha256,checkpoint.sha256} >> inputs.sha256
done
python3 -IsB audit.py "$base/runs"
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 history.json > artifacts.sha256
echo G434_Q_HISTORY_LOGS_VERIFIED > COMPLETE
