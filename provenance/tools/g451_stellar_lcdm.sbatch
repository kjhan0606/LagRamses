#!/bin/bash
#SBATCH --job-name=rar-g451-sf-lcdm
#SBATCH --partition=debug,normal,normal1,normal2
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=2G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_stellar_lcdm_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_stellar_lcdm_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
out=$2
[[ $# -ge 2 && $# -le 3 && $rev =~ ^[0-9a-f]{40}$ && $out == "$base"/runs/g451_stellar_lcdm_???????? ]]
prior=${3:-}
if [[ -n $prior ]]; then
    [[ $prior == "$base/runs/g451_stellar_lcdm_bLA5BiPZ" && $prior != "$out" ]]
    (cd "$prior"
     echo 'bfa908a3e6d8b50cdc7b5414e1a0db238eb6553a7317c80908a4314bcb08b095  inputs.sha256' | sha256sum --strict --status -c -
     sha256sum --strict --status -c inputs.sha256 parents.sha256
     grep -Fxq 1919412 claimed/id
     test -f FAILED)
fi
[[ $SLURM_NTASKS == 8 && $SLURM_CPUS_PER_TASK == 1 && $SLURM_MEM_PER_CPU == 2048 ]]
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
src=$base/runs/peak_l_p3r_AddKbgNh
baseline=$base/builds/g451_capped_reader_l_1911552
reader=$base/builds/g451_live_reader_l_1897471
draws=$base/analysis/g451_stellar_draws_1919376
show(){ git -C "$repo" show "$rev:$1"; }
cd "$out"
test "$out" = "$(pwd -P)"
cmp "$0" <(show provenance/tools/g451_stellar_lcdm.sbatch)
mkdir claimed
echo "$SLURM_JOB_ID" >claimed/id
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
cat >parents.sha256 <<EOF
96f60dc908550f0553208198c626593bcdf40530f198172392d57c1611f16219  $reader/artifacts.sha256
964f6642e30f65788fda3c0b3843909f726dbe3b38bd4f26c925eb161c8735a3  $src/inputs.sha256
82461fbe32bcca09b2cf56af66791962c61a8ff4403edb8c826e6eba75b01bcb  $baseline/artifacts.sha256
c5e005ad42047dcdd12ce93b9b5fa64b5fbbf7a42bac8bdb107a0efcf7af15dd  $draws/artifacts.sha256
e7300ffddc2f50348595e34d1376ed92e7825a4c090daec2b204a76f98b4d103  $draws/l/star_formation.kjhan.o
141de52797318a506881ed8ff755f5c1b97d3d15814b6ca6a18c95ea968ca334  runtime.sh
EOF
show provenance/tools/zoom_hydro_runtime.sh >runtime.sh
sha256sum --strict --status -c parents.sha256
(cd "$src"; sha256sum --strict --status -c inputs.sha256)
(cd "$draws"; sha256sum --strict --status -c artifacts.sha256 source.sha256 parents.sha256)
(cd "$baseline"; sha256sum --strict --status -c artifacts.sha256 binary.sha256 unchanged.sha256)
(cd "$reader"; sha256sum --strict --status -c artifacts.sha256 binary.sha256 unchanged.sha256 inputs.sha256)
cmp "$reader/link.txt" "$baseline/link.txt"
cmp "$reader/source/bin/star_formation.kjhan.o" "$baseline/source/bin/star_formation.kjhan.o"
if [[ -n $prior ]]; then
    ln -s "$prior/continuous" .
    (cd "$prior"; sha256sum continuous/output_0000{1,2}/* resume/output_00002/*) >previous.sha256
fi
cmp "$draws/patch/lagRamses/rar_stellar_seed.inc" <(show patch/lagRamses/rar_stellar_seed.inc)
cmp "$draws/patch/lagRamses/star_formation.kjhan.f90" <(show patch/lagRamses/star_formation.kjhan.f90)
for arm in continuous resume; do
    cmp "$arm/effective.nml" "$src/$arm/effective.nml"
    if [[ -z $prior || $arm == resume ]]; then test ! -L "$arm"; fi
done
cmp continuous/ic_sink "$src/continuous/ic_sink"
for data in ic3 ic4 ssp; do ln -s "$src/$data" .; done
cp "$src/cooling.sh" .
model=l
source runtime.sh
unset RAR_BASE_TREE_AUDIT
export RAR_SINK_POSITION_LEDGER=1 RAR_SINK_ACCRETION_LEDGER=1 RAR_AGN_COMMIT_LEDGER=1
env | grep -E '^(RAR_|PHASE0_|I_MPI_|OMP_|MKL_)' | LC_ALL=C sort >runtime.txt
mpiifx --version >compiler.txt
cmp compiler.txt "$draws/compiler.txt"
for arm in continuous resume; do
if [[ $arm == continuous ]]; then
    if [[ -n $prior ]]; then continue; fi
    source_build=$baseline
else
    source_build=$reader
fi
read -ra spec <"$source_build/link.txt"
link=()
for arg in "${spec[@]}"; do
    case "$arg" in
        star_formation.kjhan.o) link+=("$draws/l/$arg") ;;
        *.o) link+=("$source_build/source/bin/$arg") ;;
        ramses_final3d) link+=("$arm.bin") ;;
        *) link+=("$arg") ;;
    esac
done
printf '%s\n' "${link[@]}" >"$arm.link"
grep -Fxq "$draws/l/star_formation.kjhan.o" "$arm.link"
"${link[@]}" >"$arm.link.log" 2>&1
done
grep -aFq RAR_LCDM_RESTORED_DM_V1 resume.bin
for file in g451_stellar_lcdm.py g451_stellar_ranks.py g451_repack.py g451_hilbert.py g451_live_header.py; do
    show "provenance/tools/$file" >"$file"
done
show patch/cuRamses/hilbert.f90 >hilbert.f90
free=$(df -B1 --output=avail "$base" | tail -1)
(( free > 2*1024**3 ))
cat >policy.txt <<EOF
Short LCDM gas and CDM test on eight ranks. One pre-existing sink. No change to G451.
$out/continuous/effective.nml and $out/resume/effective.nml use noutput=3.
aout=0.024,0.027,1.1. The first output is read on restart. The last target is unreachable.
match_aout=false. tout=3*1e100 and foutput=fbackup=1000000000.
No backups. Free bytes $free.
EOF
if [[ -n $prior ]]; then
    echo "Reuse $prior/continuous/effective.nml and both existing outputs. One new dump about 43 MiB." >>policy.txt
else
    echo "Three dumps at about 43 MiB each, 129 MiB total." >>policy.txt
fi
cat policy.txt
sha256sum job.sbatch revision.txt claimed/id runtime.sh cooling.sh *.py hilbert.f90 runtime.txt \
    compiler.txt *.link *.bin policy.txt continuous/ic_sink {continuous,resume}/effective.nml >inputs.sha256
python_test(){ env -u LD_LIBRARY_PATH -u PYTHONHOME -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -IsB "$@"; }
for arm in continuous resume; do
    if [[ -n $prior && $arm == continuous ]]; then continue; fi
    (
        cd "$arm"
        if [[ $arm == resume ]]; then
            ln -s ../continuous/output_00001 .
            export RAR_HDF5_PRESERVE_HILBERT=1
        fi
        srun --mpi=pmi2 --kill-on-bad-exit=1 --cpu-bind=cores --distribution=block:block \
            --output=rank_%t.log --error=rank_%t.log "../$arm.bin" effective.nml </dev/null >launcher.log 2>&1
        bash ../cooling.sh . 8
        shopt -s nullglob
        dumps=(output_*); backups=(backup_*); logs=(rank_*.log)
        [[ ${dumps[*]} == 'output_00001 output_00002' && ${#backups[@]} == 0 && ${#logs[@]} == 8 ]]
        for i in 1 2; do
            grep -Fxq "0000$i" "output_0000$i/COMPLETE"
            test -s "output_0000$i/data_0000$i.h5"
        done
        for marker in 'Run completed' 'FFTW3 CPU direct Poisson solver enabled' 'FFT direct solve DONE' RAR_SINK_TREE_APPEND_REBUILD_V1; do
            grep -Fq "$marker" rank_0.log
        done
        if grep -Eiq 'failed to converge|NaN/Inf detected|ERROR:|FATAL:|did not converge|godunov\+sync lev=|MPI_ABORT|NaN_CHK.*= *[1-9]|neg_cells= *[1-9]' rank_*.log; then exit 1; fi
        if [[ $arm == resume ]]; then
            grep -Fq STELLAR_SOURCE_RESTART_IDENTITY_PASS rank_0.log
            grep -Fq 'saved Hilbert ownership' rank_0.log
            grep -Eq 'RAR_LCDM_RESTORED_DM_V1 +960 *$' rank_0.log
        else
            grep -Fq 'Sink IC loaded: added=1' rank_0.log
            grep -Fq 'IC/namelist omega_b consistent' rank_0.log
        fi
    )
done
python_test g451_stellar_lcdm.py ${prior:+"$prior"}
sha256sum --strict --status -c inputs.sha256 parents.sha256
targets=(continuous/output_00001 continuous/output_00002 resume/output_00002)
if [[ -n $prior ]]; then
    (cd "$prior"; sha256sum --strict --status -c "$out/previous.sha256")
    targets=(resume/output_00002)
fi
for dir in "${targets[@]}"; do
    [[ -d $dir && ! -L $dir ]]
    sha256sum "$dir"/* >>snapshots.sha256
    stat -c '%n %s' "$dir"/* >>cleanup.txt
done
test -L resume/output_00001
unlink resume/output_00001
for dir in "${targets[@]}"; do
    for file in "$dir"/*; do [[ -f $file && ! -L $file ]]; unlink "$file"; done
    rmdir "$dir"
done
sha256sum inputs.sha256 parents.sha256 {continuous,resume}/rank_*.log \
    {continuous,resume}/agn_coarse_state_v1.jsonl result.json snapshots.sha256 cleanup.txt >artifacts.sha256
echo G451_STELLAR_LCDM_VERIFIED >COMPLETE
