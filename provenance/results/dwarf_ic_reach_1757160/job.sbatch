#!/bin/bash
#SBATCH --job-name=rar-ic-reach
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_ic_reach_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_ic_reach_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?revision}
g=${2:?group}
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/dwarf_ic_reach.sbatch")
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 2147483648
root=$base/dwarf_ic_reach_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
mkdir products
cp "$0" job.sbatch
echo "$rev" > revision.txt
printf 'Read existing GRAFIC and parent membership only. No dumps or backups. group=%s free_bytes=%s\n' "$g" "$free" > output_policy.txt
case "$g" in
    973) ic=$base/../initial_conditions/lcdm_g973_l12_1757119
        last=012
        expected=52cb2c3ac42e5f795eb264aafbf826465326becb
        marker=DWARF_G973_INITIAL_CONDITIONS_ONLY ;;
    1059) ic=$base/../initial_conditions/lcdm_g1059_l11_1756821
        last=011
        expected=2dd2ba7d3a95ed4e33703ec577647d0794f59622
        marker=GEOMETRY_CHECKED_ONLY ;;
    *) exit 2 ;;
esac
src=$base/dwarf_trace_members_1757133
cmp "$src/artifacts.sha256" <(git -C "$repo" show "$rev:provenance/results/dwarf_trace_members_1757133/artifacts.sha256")
grep -Fxq DWARF_MEMBERS_256_VERIFIED "$src/COMPLETE"
(cd "$src";sha256sum -c --status artifacts.sha256)
grep -Fxq "$expected" "$ic/revision.txt"
grep -Fxq "$marker" "$ic/COMPLETE"
sha256sum "$src"/{artifacts.sha256,products/blocks.npz} "$ic"/{COMPLETE,artifacts.sha256,revision.txt,inputs.sha256} > parents.sha256
for path in points.txt audit.json ics/level_008/ic_deltab ics/level_${last}/ic_{refmap,poscx,poscy,poscz};do
    file=artifacts.sha256
    if [[ $path == points.txt ]];then file=inputs.sha256;fi
    awk -v p="$path" -v src="$ic" '$2==p {print $1 "  " src "/" $2;found++} END{if(found!=1)exit 1}' "$ic/$file" >> parents.sha256
done
sha256sum -c --status parents.sha256
git -C "$repo" archive "$rev" provenance/tools/{dwarf_ic_reach,lcdm_g434_displaced,lcdm_g434_trace_density,rar_dwarf_rank,test_g434_displaced}.py | tar -xf -
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONOPTIMIZE=0
py=/home/kjhan/miniconda3/bin/python
(cd provenance/tools;env -u LD_LIBRARY_PATH "$py" -B -m unittest -v test_g434_displaced) > products/tests.txt 2>&1
srun -n1 env -u LD_LIBRARY_PATH "$py" -B provenance/tools/dwarf_ic_reach.py "$g" "$ic" "$src/products/blocks.npz" products > products/checks.txt
sha256sum -c --status parents.sha256
sha256sum revision.txt output_policy.txt job.sbatch parents.sha256 products/* > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo DWARF_REACH_${g}_VERIFIED > COMPLETE
