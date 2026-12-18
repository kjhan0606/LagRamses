#!/bin/bash
#SBATCH --job-name=rar-cloud-follow
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_cloud_follow_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_cloud_follow_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=$PWD
b=/gpfs/kjhan/RAR_QUMOND
parent=$b/runs/peak_cloud_limited_v1
export TEST_BOOST=0.4
old=$b/runs/peak_cloud_move_v2
out=$b/analysis/peak_cloud_follow_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_cloud_follow.sbatch")
cp "$0" job.sbatch
echo "$1" > revision.txt
(cd "$parent";sha256sum --strict --status -c inputs.sha256;grep -Fq 'Run completed' run/rank_0.log)
cmp <(grep -E "  (ic|ssp|patch)" "$old/inputs.sha256") <(grep -E "  (ic|ssp|patch)" "$parent/inputs.sha256")
cmp "$old/run/effective.nml" <(sed "/^ slope_type=9$/d" "$parent/run/effective.nml")
for part in .text .rodata .data;do
    for side in "$old" "$parent";do
        objcopy --dump-section "$part=section" "$side/bin/ramses_final3d" copy.elf
        test -s section
        sha256sum section >> sections.txt
    done
done
ln -s "$parent/run" .
for name in peak_cloud_move peak_cloud_follow;do
    git -C "$repo" show "$1:provenance/tools/$name.py" > "$name.py"
done
sha256sum run/particle*.tsv run/rank_*.log run/effective.nml > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -EB peak_cloud_follow.py > result.txt
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 *.py sections.txt result.txt coverage.tsv > artifacts.sha256
echo CLOUD_FOLLOW_VERIFIED > COMPLETE
