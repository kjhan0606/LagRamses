#!/bin/bash
#SBATCH --job-name=rar-g451-l13-clock-build
#SBATCH --partition=debug,normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_l13_clock_build_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_l13_clock_build_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $# == 1 && $rev =~ ^[a-f0-9]{40}$ && $SLURM_NTASKS == 1 ]]
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g451_l13_clock_build.sbatch")
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
native=$base/builds/g451_capped_reader_l_1911552
clock=$base/builds/g451_force_clock_1900059
baseline=$base/builds/peak_morton_1791971
validated=$base/runs/g451_first_l_1914693
(cd "$native"; grep -Fxq G451_CAPPED_READER_L_BUILD_VERIFIED COMPLETE
 sha256sum --strict --status -c artifacts.sha256 unchanged.sha256 binary.sha256 parent.sha256)
(cd "$clock"; grep -Fxq G451_FORCE_CLOCK_BUILT COMPLETE
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256 unchanged.sha256 binary.sha256 parents.sha256)
(cd "$baseline"; grep -Fxq WIDE_BUILD_VERIFIED COMPLETE
 sha256sum --strict --status -c artifacts.sha256 objects.sha256)
(cd "$validated"; grep -Fxq 'G451_INITIAL_STEP_VERIFIED l' COMPLETE
 sha256sum --strict --status -c artifacts.sha256
 test "$(sha256sum ramses_final3d)" = "$(grep '  ramses_final3d$' inputs.sha256)"
 cmp ramses_final3d "$native/source/bin/ramses_final3d")
baseline_digest=$(sha256sum "$baseline/artifacts.sha256")
grep -Fxq "$baseline_digest" "$native/parent.sha256"
grep -Fxq "$baseline_digest" "$clock/parents.sha256"
step=source/bin/amr_step.jaehyun.o
cmp "$native/$step" "$baseline/$step"
cmp "$clock/original.f90" "$baseline/source/patch/lagRamses/amr_step.jaehyun.f90"
cmp "$native/compiler.txt" "$clock/compiler.txt"
test "$(df -B1 --output=avail "$base" | tail -1)" -gt 2147483648
out=$base/builds/g451_l13_clock_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Private relink. Two instrumented samples of gravity. New simulation outputs and backups: 0.' >policy.txt
mkdir -p source/bin
cp "$native"/source/bin/*.{mod,o} source/bin/
sha256sum "$native"/{artifacts.sha256,binary.sha256} "$clock"/{artifacts.sha256,binary.sha256,original.f90} \
    "$baseline/artifacts.sha256" "$validated/artifacts.sha256" >parents.sha256
{
    awk '$2 != "source/bin/amr_step.jaehyun.o"' "$native/unchanged.sha256"
    awk '$2 == "source/bin/init_refine.o"' "$native/binary.sha256"
} >unchanged.sha256
sha256sum --strict --status -c unchanged.sha256
cp "$clock/$step" "$step"
test "$(sha256sum "$step")" = "$(awk '$2 == "source/bin/amr_step.jaehyun.o"' "$clock/binary.sha256")"
cp "$native/link.txt" link.txt
test "$(wc -l <link.txt)" = 1
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
mpiifx --version >compiler.txt
cmp compiler.txt "$native/compiler.txt"
read -ra link <link.txt
(cd source/bin; "${link[@]}") >build.log 2>&1
grep -aqF clock_cells.txt source/bin/ramses_final3d
grep -aqF RAR_GRAFIC_INIT_REFMAP_V1 source/bin/ramses_final3d
sha256sum --strict --status -c parents.sha256 unchanged.sha256
sha256sum "$step" source/bin/ramses_final3d >binary.sha256
sha256sum job.sbatch revision.txt policy.txt parents.sha256 unchanged.sha256 link.txt compiler.txt \
    build.log binary.sha256 >artifacts.sha256
echo G451_L13_FORCE_CLOCK_BUILT >COMPLETE
