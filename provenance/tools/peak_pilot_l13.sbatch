#!/bin/bash
#SBATCH --job-name=rar-zoom-L13
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=128G
#SBATCH --time=06:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_pilot_l13_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_pilot_l13_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/initial_conditions
rev=$1
site=$2
last=${3:-13}
[[ "$last" == 13 || "$last" == 14 ]]
test "$site" = l_PP
prior=$base/peak_pilot_zoom_1775366
(cd "$prior";grep -Fxq PAIRED_ZOOM_MEASURED COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_pilot_l13.sbatch")
binary=$base/qumond_g434_zoom_ic_1762920/build/MUSIC
printf '%s  %s\n' 841e891a916df55b1bec52d1ac3789f7384288bb23987185d7a665089052819f "$binary" | sha256sum --strict --status -c -
budget=38654705664
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt $((2*budget))
root=$base/peak_pilot_l${last}_$SLURM_JOB_ID
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
cp "$0" job.sbatch
echo "Site=$site z99 100 Mpc/h L8-$last Q and LCDM registration only. No snapshots or backups. Budget=$budget free=$free" > output_policy.txt
ln -s "$base/peak_parent_music_1772889" parent
(cd parent;grep -Fxq PAIRED_PARENT_FIELDS_VERIFIED COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
git -C "$repo" show "$rev:provenance/results/peak_zoom_sites_1774962/pilot.tsv" > pilot.tsv
for name in peak_pilot_zoom qumond_peak_zoom_registration lcdm_g434_music_replay qumond_parent_spectra;do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
mkdir -p {q,l}/work
for key in q l;do cp "parent/$key/transfer_z99.dat" "$key/";done
export OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
py=/home/kjhan/miniconda3/bin/python3
if [[ $last == 14 ]];then
    ln -s "$base/peak_pilot_l13_1775518" previous
    (cd previous;grep -Fxq PAIRED_L13_MEASURED COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
fi
"$py" -B peak_pilot_zoom.py prepare "$site" "$last"
for key in q l;do
    cmp "$key/transfer_z99.dat" "$prior/$key/transfer_z99.dat"
    if [[ $last == 14 ]];then
        cmp "$key/transfer_z99.dat" "previous/$key/transfer_z99.dat"
        continue
    fi
    cmp <(sed -e "s/^levelmax = 13$/levelmax = 10/" -e "/^seed\\[1[123]\\]/d" "$key/work/music.conf") "$prior/$key/work/music.conf"
done
sha256sum *.py job.sbatch revision.txt output_policy.txt pilot.tsv parent/{inputs.sha256,artifacts.sha256,wnoise_0008.bin} {q,l}/{transfer_z99.dat,work/music.conf} "$binary" > inputs.sha256
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export PATH=/opt/ohpc/pub/intel/oneapi-2025.03/mpi/2021.17/bin:/home/kjhan/miniconda3/bin:$PATH
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:/home/kjhan/miniconda3/lib:${LD_LIBRARY_PATH:-}
for key in q l;do
    (cd "$key/work"; srun --mpi=pmi2 "$binary" music.conf > ../music.log 2>&1)
    grep -Fq 'Reading compact MUSIC white noise file' "$key/work/music.conf_log.txt"
    grep -Fq 'Input transfer table covers the nonzero Fourier modes' "$key/work/music.conf_log.txt"
    grep -Fq 'Done!' "$key/music.log"
done
for lev in $(seq -f "%03g" 8 "$last");do
    cmp q/work/wnoise_0$lev.bin l/work/wnoise_0$lev.bin
done
if [[ $last == 14 ]];then
    prior=$(readlink -f previous)
    base_level=13
else
    base_level=10
    cmp q/work/wnoise_0008.bin "$prior/q/work/wnoise_0008.bin"
fi
for lev in $(seq -f "%03g" 8 "$base_level");do
    if cmp -s q/work/wnoise_0$lev.bin "$prior/q/work/wnoise_0$lev.bin";then state=identical;else state=different;fi
    echo "L$lev versus pilot L$base_level cache: $state" >> cache_comparison.txt
done
env -u LD_LIBRARY_PATH "$py" -B peak_pilot_zoom.py verify "$site" "$last" > summary.json 2> measures.txt
sha256sum --strict --status -c inputs.sha256
test "$(du -sb . |cut -f1)" -lt "$budget"
sha256sum {q,l}/{work/wnoise_*.bin,work/music.conf_log.txt,music.log,ics/level_*/ic_*} > products.sha256
sha256sum job.sbatch revision.txt output_policy.txt inputs.sha256 products.sha256 cache_comparison.txt summary.json measures.txt pilot.tsv > artifacts.sha256
echo "PAIRED_L${last}_MEASURED" > COMPLETE
