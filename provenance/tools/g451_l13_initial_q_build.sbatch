#!/bin/bash
#SBATCH --job-name=rar-g451-l13-initial-q-build
#SBATCH --partition=debug,normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=6G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_l13_initial_q_build_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_l13_initial_q_build_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $# == 1 && $rev =~ ^[a-f0-9]{40}$ ]]
show(){ git -C "$repo" show "$rev:$1"; }
cmp "$0" <(show provenance/tools/g451_l13_initial_q_build.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
ref=$base/builds/peak_morton_1793072
donor=$base/runs/peak_qpp_p3_epoch_q_1793174
[[ $(df -B1 --output=avail "$base" | tail -1) -gt 2147483648 ]]
out=$base/builds/g451_l13_initial_q_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Isolated QUMOND CPU link with one modified initial refinement object. Zero simulation outputs.' >policy.txt
printf 'c17cac5ea29321c51799d132f23348ae055f09437dea171d479e34670dba9d8d  %s/artifacts.sha256\n' "$ref" >parent.sha256
sha256sum --strict --status -c parent.sha256
(cd "$ref"; sha256sum --strict --status -c artifacts.sha256 objects.sha256 inputs.sha256)
cmp "$ref/source/bin/ramses_final3d" "$donor/ramses_final3d"
mkdir -p source/bin source/patch/{cuRamses,lagRamses}
cp "$ref/source/bin/"*.{o,mod} source/bin/
cp "$ref/source/patch/lagRamses/amr_index.h" source/patch/lagRamses/
show patch/cuRamses/init_refine.f90 >source/patch/cuRamses/init_refine.f90
grep -vE '  source/bin/init_refine\.o$' "$ref/objects.sha256" >unchanged.sha256
grep -E '^mpiifx .* -c ../patch/cuRamses/init_refine\.f90 -o init_refine\.o$' "$ref/make.log" >compile.txt
grep '^mpiifx .* -o ramses_final3d ' "$ref/make.log" >link.txt
test "$(wc -l <compile.txt)" = 1
test "$(wc -l <link.txt)" = 1
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
mpiifx --version >compiler.txt
cmp compiler.txt "$ref/compiler.txt"
read -ra compile <compile.txt
read -ra link <link.txt
(cd source/bin; "${compile[@]}") >compile.log 2>&1 &
compile_pid=$!
sha256sum --strict --status -c unchanged.sha256 parent.sha256 >integrity.log 2>&1 &
integrity_pid=$!
status=0
wait "$compile_pid" || status=$?
wait "$integrity_pid" || status=$?
((status == 0))
(cd source/bin; "${link[@]}") >link.log 2>&1
grep -aFq RAR_GRAFIC_INIT_BALANCE_V1 source/bin/ramses_final3d
sha256sum source/bin/{init_refine.o,ramses_final3d} >binary.sha256
sha256sum job.sbatch revision.txt policy.txt parent.sha256 compiler.txt compile.txt link.txt compile.log integrity.log link.log \
    source/patch/{cuRamses/init_refine.f90,lagRamses/amr_index.h} unchanged.sha256 binary.sha256 >artifacts.sha256
echo G451_L13_Q_INITIAL_BALANCE_BUILD_VERIFIED >COMPLETE
