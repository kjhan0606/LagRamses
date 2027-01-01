#!/bin/bash
#SBATCH --job-name=rar-g451-music-longwaves
#SBATCH --partition=normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=00:15:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_music_longwaves_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_music_longwaves_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
revision=${1:?Specify the committed RAR source revision}
[[ $# == 1 && $revision =~ ^[0-9a-f]{40}$ && $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 4 ]]
show(){ git -C "$repo" show "$revision:provenance/$1"; }
cmp "$0" <(show tools/g451_music_longwaves.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"

seed=$base/initial_conditions/g451_l13_ic_pair_1912083
parent=$base/initial_conditions/qumond_g434_zoom_ic_1762884
serial=$base/analysis/g451_music_threads_1911887
transfer=$base/initial_conditions/qumond_peak_l13_ic_1768731/transfer_z99.dat
music_rev=fb3cd8c1a888c1841f1764438cab5b0547f3bdee
grep -Fxq "$music_rev" "$seed/music_revision.txt"
test "$(git -C "$parent/source" rev-parse HEAD)" = "$music_rev"
git -C "$parent/source" diff --quiet "$music_rev" -- src
test -s "$seed/COMPLETE"
grep -Fxq G451_MUSIC_THREADS_VERIFIED "$serial/COMPLETE"
cmp "$seed/q/music.conf" <(show results/g451_l13_ic_pair_1912083/q/music.conf.gz | gzip -dc)
cmp "$seed/noise.sha256" <(show results/g451_l13_ic_pair_1912083/noise.sha256)
sha256sum --strict --status -c <(cat <<END
b5035553ee63cadaa409ad1861084d236ee3d06f2c2b2a8fb5f13ab364b120b4  $parent/source/src/plugins/transfer_camb.cc
f393625be2e424b6e2c8331969032f6fdc647ff9577d16b8fa094e2e60f1409b  $parent/source/src/plugins/output_grafic2.cc
bcf142446f0618b9470a266f2bd85c8bc3467834c61223a15e793339d4f686e5  $serial/MUSIC_serial_poisson
568e0e44d2032de69fa7d2c8222d97dbfec1c30cfa9589018fc0d3d0dd88f260  $serial/poisson.o
ecceec6d57c77b86ac8cbcdfd92218435b3d011b823dcfdaad9f3bad57323114  $transfer
END
)

budget=$((2*1024**3))
free=$(df -B1 --output=avail "$base" | tail -1)
(( free > 2*budget ))
out=$base/analysis/g451_music_longwaves_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$revision" >revision.txt
printf '%s\n' "$music_rev" >music_revision.txt
printf '%s\n' "G451 z=99 QUMOND gas tests on one periodic 256^3 grid. Three temporary GRAFIC sets, zero RAMSES snapshots and zero backups." \
    "Do not use these uniform test fields for the zoom. Effective configurations are $out/{archived,full,long,invalid}/music.conf." \
    "The original production normalization, transfer table and L8 phase field are shared. The sole physical intervention is a cutoff at k = 2*pi*8/25 h/Mpc." \
    "An opt-in writer audit stores the axial plane sums before rounding to float32." \
    "Temporary storage allowance $budget bytes. Available bytes $free." >policy.txt
cat policy.txt
for name in g451_music_longwaves test_g451_music_longwaves g451_grafic_cutoff lcdm_g434_music_replay \
            zoom_target_grids dwarf_zoom_regions dwarf_enclosure rar_dwarf_rank; do
    show "tools/$name.py" >"$name.py"
done

module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export OMP_NUM_THREADS=4 OMP_THREAD_LIMIT=4 OMP_DYNAMIC=FALSE OMP_PLACES=cores OMP_PROC_BIND=close
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export I_MPI_FABRICS=shm:ofi I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
unset PYTHONPATH PYTHONOPTIMIZE PYTHONHOME
python=/home/kjhan/miniconda3/bin/python
py(){ env -u LD_LIBRARY_PATH "$python" -sB "$@"; }
py -m unittest -v test_g451_music_longwaves >tests.txt 2>&1
py g451_music_longwaves.py prepare "$seed/q/music.conf" "$out"
gcc_dir=/opt/ohpc/pub/compiler/gcc/13.2.0/bin
test "$("$gcc_dir/gcc" -dumpfullversion)" = 13.2.0
PATH="$gcc_dir:$PATH" "$python" -sB g451_music_longwaves.py build "$parent" "$serial" >relink.log 2>&1 ||
    { cat relink.log >&2; false; }

sed -n '1p' "$seed/noise.sha256" >noise.sha256
grep -Eq '^[0-9a-f]{64}  wnoise_0008\.bin$' noise.sha256
cp -- "$seed/l/wnoise_0008.bin" ./
chmod 0400 wnoise_0008.bin
sha256sum --strict --status -c noise.sha256
sha256sum "$seed/q/music.conf" "$seed/noise.sha256" "$seed/l/wnoise_0008.bin" \
    "$transfer" "$parent/source/src/plugins/transfer_camb.cc" "$parent/source/src/plugins/output_grafic2.cc" "$serial/poisson.o" \
    "$serial/MUSIC_serial_poisson" >parents.sha256
sha256sum *.py job.sbatch revision.txt music_revision.txt policy.txt noise.sha256 parents.sha256 \
    {archived,full,long,invalid}/music.conf transfer_camb.cc transfer_cutoff.diff \
    output_grafic2.cc grafic_axis_modes.diff MUSIC_longwaves >inputs.sha256

srun_music(){ srun --mpi=pmi2 --cpu-bind=cores --cpus-per-task="$SLURM_CPUS_PER_TASK" "$1" music.conf; }
for arm in archived full long; do
    executable=$out/MUSIC_longwaves
    if [[ $arm == archived ]]; then executable=$serial/MUSIC_serial_poisson; fi
    ln -s ../wnoise_0008.bin "$arm/wnoise_0008.bin"
    start=$SECONDS
    (cd "$arm"; srun_music "$executable" >music.log 2>&1)
    printf '%s\t%s\n' "$arm" "$((SECONDS - start))" >>elapsed.tsv
    grep -Fq 'Input transfer table covers the nonzero Fourier modes at levels 8--8' "$arm/music.conf_log.txt"
    if [[ $arm == long ]]; then
        grep -Fq 'G451_LONG_WAVE_CUTOFF kmax_hmpc=' "$arm/music.conf_log.txt"
    elif grep -Fq 'G451_LONG_WAVE_CUTOFF' "$arm/music.conf_log.txt"; then
        exit 1
    fi
done
if (cd invalid; srun_music "$out/MUSIC_longwaves" >music.log 2>&1); then
    printf '%s\n' 'The native reader accepted a non-positive cutoff' >&2
    exit 1
fi
grep -Fq 'setup.transfer_kmax_hmpc must be finite and positive' invalid/music.log

py g451_music_longwaves.py compare "$out" >comparison.json
sha256sum --strict --status -c noise.sha256 parents.sha256 inputs.sha256
sha256sum {archived,full,long}/ics/level_008/ic_* >fields.sha256

printf 'bytes\tpath\n' >temporary_cleanup.tsv
for file in {archived,full,long}/ics/level_008/{ic_deltab,ic_velbx,ic_velby,ic_velbz} wnoise_0008.bin; do
    printf '%s\t%s\n' "$(stat -c '%s' -- "$file")" "$file" >>temporary_cleanup.tsv
    rm -- "$file"
    test ! -e "$file"
done
for arm in archived full long; do rm -- "$arm/wnoise_0008.bin"; done
sha256sum job.sbatch revision.txt music_revision.txt policy.txt noise.sha256 parents.sha256 \
    inputs.sha256 tests.txt elapsed.tsv relink.log comparison.json fields.sha256 temporary_cleanup.tsv \
    {archived,full,long,invalid}/music.log {archived,full,long}/music.conf_log.txt \
    {full,long}/ic_*_axis.tsv >artifacts.sha256
echo G451_LONG_WAVE_UNIFORM_IC_VERIFIED >COMPLETE
