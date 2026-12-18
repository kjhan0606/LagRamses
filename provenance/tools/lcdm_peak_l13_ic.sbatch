#!/bin/bash
#SBATCH --job-name=rar-lcdm-peak-l13
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=128G
#SBATCH --time=04:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/lcdm_peak_l13_ic_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/lcdm_peak_l13_ic_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
runner=provenance/tools/lcdm_peak_l13_ic.sbatch
cmp "$0" <(git -C "$repo" show "$rev:$runner")
q=$base/initial_conditions/qumond_peak_l13_ic_1768731
l=$base/initial_conditions/lcdm_g434_enclosing_z99_1746560
music=$base/initial_conditions/qumond_g434_zoom_ic_1762920/build/MUSIC
(cd "$q"; grep -Fxq QUMOND_PEAK_L13_IC_MEASURED COMPLETE; sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
(cd "$l"; grep -Fxq Z99_GROUP434_IC_AND_RAW_FIELD_COMPARISON_COMPLETE COMPLETE
 grep -E '  (g434/music.conf|200/settings.json|200/transfer_z99.dat|lcdm_g205_z99_highk_camb.py)$' artifacts.sha256 | sha256sum --strict --status -c -)
free=$(df -B1 --output=avail "$base"|tail -1)
budget=34359738368
test "$free" -gt "$((2*budget))"
root=$base/initial_conditions/lcdm_peak_l13_ic_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
mkdir -p zoom/g434
cp "$0" job.sbatch
echo "$rev" > revision.txt
for name in lcdm_peak_l13_ic lcdm_g205_z99_highk_camb lcdm_g434_music_replay; do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
cmp lcdm_g205_z99_highk_camb.py "$l/lcdm_g205_z99_highk_camb.py"
ln -s "$q/phase_anchor.bin" phase_anchor.bin
printf '%s\n' "z99 LCDM peak-centred MUSIC ICs. Same phase and geometry test only. No RAMSES dumps or backups. Budget=$budget free=$free." > output_policy.txt
sha256sum revision.txt job.sbatch *.py output_policy.txt phase_anchor.bin "$music" "$q/artifacts.sha256" "$l/artifacts.sha256" > inputs.sha256
py=/home/kjhan/miniconda3/bin/python3
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
export RAR_CAMB_OUTPUT="$root" RAR_CAMB_SAMPLING=200 RAR_CAMB_REDSHIFT=99 RAR_CAMB_KMAX_MPC=1280
case ${2:-fresh} in
    fresh) srun -n1 -c4 env -u LD_LIBRARY_PATH "$py" -B lcdm_g205_z99_highk_camb.py > camb.log ;;
    1772665)
        parent=$base/initial_conditions/lcdm_peak_l13_ic_1772665
        (cd "$parent"; sha256sum --strict --status -c inputs.sha256)
        cmp lcdm_g205_z99_highk_camb.py "$parent/lcdm_g205_z99_highk_camb.py"
        cp "$parent"/{settings.json,camb.log,transfer_z99.dat} .
        echo 'e8311651501f110b0bde45b2aab9dfb6c0de795e50cb5ff54a4c459b52b6cb50  settings.json
a3ef00c3890eba8ee798ce15c45be31d9cd1e240e72cf6a0b5c2725af109aee7  transfer_z99.dat' | sha256sum --strict --status -c -
        cmp camb.log settings.json
        sha256sum "$parent/inputs.sha256" >> inputs.sha256 ;;
    *) exit 2 ;;
esac
env -u LD_LIBRARY_PATH "$py" -B lcdm_peak_l13_ic.py prepare "$q" "$l"
export OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export PATH=/opt/ohpc/pub/intel/oneapi-2025.03/mpi/2021.17/bin:/home/kjhan/miniconda3/bin:$PATH
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:/home/kjhan/miniconda3/lib:${LD_LIBRARY_PATH:-}
(cd zoom/g434; srun --mpi=pmi2 -n1 -c1 "$music" music.conf > ../music.log 2>&1)
if grep -Eiq 'ERROR:|FATAL|invalid conversion|(^|[^[:alpha:]])nan([^[:alpha:]]|$)' zoom/music.log; then exit 1; fi
for lev in 0008 0009 0010 0011 0012 0013; do
    f=zoom/g434/wnoise_$lev.bin
    cmp "$f" "$q/$f"
done
env -u LD_LIBRARY_PATH "$py" -B lcdm_peak_l13_ic.py verify "$q"
test "$(du -sb . | cut -f1)" -lt "$budget"
sha256sum -c --status inputs.sha256
sha256sum inputs.sha256 settings.json transfer_z99.dat camb.log transfer_check.json matched.json zoom/music.log zoom/g434/music.conf* zoom/g434/wnoise_*.bin zoom/ics/level_*/ic_* > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo LCDM_PEAK_L13_PHASE_AND_MASK_VERIFIED > COMPLETE
