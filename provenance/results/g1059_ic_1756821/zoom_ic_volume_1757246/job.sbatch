#!/bin/bash
#SBATCH --job-name=rar-ic-volume
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/zoom_ic_volume_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/zoom_ic_volume_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?revision}
g=${2:?group}
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/zoom_ic_volume.sbatch")
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 2147483648
root=$base/zoom_ic_volume_${SLURM_JOB_ID:?}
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
    434) last=012 ;;
    *) exit 2 ;;
esac
extract(){
    local dir=$1 table=$2 path=$3
    awk -v p="$path" -v src="$dir" '{sub(/^\.\//,"",$2)} $2==p {print $1 "  " src "/" $2;found++} END{if(found!=1)exit 1}' "$table" >> parents.sha256
}
if [[ $g == 434 ]];then
    old=$base/../initial_conditions/lcdm_g434_multifluid_l12_enclosing_1596136
    new=$base/../initial_conditions/lcdm_g434_enclosing_z99_1746560
    sources=("$old" "$new")
    git -C "$repo" show "$rev:provenance/results/lcdm_g434_enclosing_audit_1596320/source_fields.sha256" > z49.sha256
    git -C "$repo" show "$rev:provenance/results/lcdm_g434_enclosing_z99_1746560/measured/artifacts.sha256" > z99.sha256
    echo "683c60d791f3d5f37d93370b8efe770bb373bd1751325db0dc434a6a4a604f59  $old/music.log" > parents.sha256
    extract "$new" z99.sha256 music.log
    for ic in "${sources[@]}";do
        extract "$ic" z99.sha256 g434/points.txt
        file=z49.sha256
        if [[ "$ic" == "$new" ]];then file=z99.sha256;fi
        for path in ics/level_008/ic_deltab ics/level_012/ic_{refmap,poscx,poscy,poscz};do
            extract "$ic" "$file" "$path"
        done
    done
else
    grep -Fxq "$expected" "$ic/revision.txt"
    grep -Fxq "$marker" "$ic/COMPLETE"
    sha256sum "$ic"/{COMPLETE,artifacts.sha256,revision.txt,inputs.sha256} > parents.sha256
    extract "$ic" "$ic/inputs.sha256" points.txt
    for path in music.log ics/level_008/ic_deltab ics/level_${last}/ic_{refmap,poscx,poscy,poscz};do
        extract "$ic" "$ic/artifacts.sha256" "$path"
    done
    sources=("$ic")
fi
sha256sum -c --status parents.sha256
git -C "$repo" archive "$rev" provenance/tools/{zoom_ic_volume,lcdm_g434_trace_density,rar_dwarf_rank}.py | tar -xf -
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONOPTIMIZE=0
srun -n1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B provenance/tools/zoom_ic_volume.py "$g" "${sources[@]}" > products/checks.txt
sha256sum -c --status parents.sha256
sha256sum revision.txt output_policy.txt job.sbatch parents.sha256 products/* > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo ZOOM_VOLUME_${g}_MEASURED > COMPLETE
