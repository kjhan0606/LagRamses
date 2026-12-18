#!/bin/bash
#SBATCH --job-name=rar-floor-bound
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=4G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_floor_bound_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_floor_bound_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
root=$base/analysis/peak_floor_bound_$SLURM_JOB_ID
mkdir "$root";cd "$root"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_floor_bound.sbatch")
cp "$0" job.sbatch
echo "$1" > revision.txt
for name in peak_floor_bound;do
    git -C "$repo" show "$1:provenance/tools/$name.py" > "$name.py"
done
sha256sum *.py job.sbatch revision.txt > inputs.sha256
pairs=(l:1774585 lfine:1775998)
if [[ $# == 2 ]];then [[ $2 =~ ^[0-9]+$ ]];pairs+=(ltight:$2);fi
for pair in "${pairs[@]}";do
    k=${pair%:*}
    ln -s "$base/runs/peak_parent_lepoch_${pair#*:}" "$k"
    (cd "$k";grep -Eq '^LCDM100_(EPOCH|SIXTEENTH)_VERIFIED$' COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
    cmp "$k/ramses_final3d" l/ramses_final3d
    cmp <(grep '  ic8/' "$k/inputs.sha256") <(grep '  ic8/' l/inputs.sha256)
    sha256sum "$k"/{inputs.sha256,artifacts.sha256,summary.json} >>inputs.sha256
done
build=$base/builds/lcdm_merged_inventory_1772767
source_dir=$base/builds/paired_fft_1760792/source
cmp l/ramses_final3d "$build/ramses_final3d"
rev=$(cat "$build/revision.txt")
test "$rev" = 7d29fe97eb4c3e470c1ec166582a4129fbab947d
for f in cooling_fine.kjhan cooling_module units;do
    cmp "$source_dir/patch/cuRamses/$f.f90" <(git -C "$repo" show "$rev:patch/cuRamses/$f.f90")
    grep -Fq "$source_dir/bin/$f.o " "$build/build.log"
    grep -F "  $source_dir/bin/$f.o" "$base/builds/qumond_g434_fft_1764118/reference_objects.sha256"|sha256sum --strict --status -c -
done
sha256sum "$source_dir"/patch/cuRamses/{cooling_fine.kjhan,cooling_module,units}.f90 "$build"/{revision.txt,build.log,ramses_final3d} >source.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB peak_floor_bound.py > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 summary.json steps.csv source.sha256 > artifacts.sha256
echo FLOOR_BOUND_VERIFIED > COMPLETE
