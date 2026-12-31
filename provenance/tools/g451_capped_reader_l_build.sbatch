#!/bin/bash
#SBATCH --job-name=rar-g451-l12-link-l
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_capped_reader_l_build_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_capped_reader_l_build_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $rev =~ ^[a-f0-9]{40}$ ]]
show(){ git -C "$repo" show "$rev:$1"; }
cmp "$0" <(show provenance/tools/g451_capped_reader_l_build.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
ref=$base/builds/peak_morton_1791971
(cd "$ref"; grep -Fxq WIDE_BUILD_VERIFIED COMPLETE
 cmp artifacts.sha256 <(show provenance/results/peak_lmpi_build_1791971/1791971_artifacts.sha256)
 sha256sum --strict --status -c artifacts.sha256 objects.sha256)
test "$(df -B1 --output=avail "$base" | tail -1)" -gt 2147483648
out=$base/builds/g451_capped_reader_l_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
printf '%s\n' 'Isolated CPU link with one replacement object. No evolution or dumps. 2 GiB allowance.' >policy.txt
sha256sum "$ref/artifacts.sha256" >parent.sha256
mkdir -p source/bin source/patch/{cuRamses,lagRamses}
cp "$ref/source/bin/"*.{mod,o} source/bin/
cp "$ref/source/patch/lagRamses/amr_index.h" source/patch/lagRamses/
show patch/cuRamses/init_refine.f90 >source/patch/cuRamses/init_refine.f90
grep -vE '  source/bin/init_refine\.o$' "$ref/objects.sha256" >unchanged.sha256
sha256sum --strict --status -c unchanged.sha256
grep -E '^mpiifx .* -c ../patch/cuRamses/init_refine\.f90 -o init_refine\.o$' "$ref/make.log" >compile.txt
grep -E '^mpiifx .* -o ramses_final3d ' "$ref/make.log" >link.txt
test "$(wc -l <compile.txt)" = 1
test "$(wc -l <link.txt)" = 1
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
mpiifx --version >compiler.txt
cmp compiler.txt "$ref/compiler.txt"
read -ra compile <compile.txt
read -ra link <link.txt
# The parent regenerated its version banner during post-build tests.
# Verify the recorded unchanged objects, including the banner object.
(cd source/bin
 "${compile[@]}"
 "${link[@]}") >build.log 2>&1
grep -aFq RAR_GRAFIC_INIT_REFMAP_V1 source/bin/ramses_final3d
sha256sum --strict --status -c unchanged.sha256 parent.sha256
sha256sum source/bin/{init_refine.o,ramses_final3d} >binary.sha256
sha256sum job.sbatch revision.txt policy.txt parent.sha256 compiler.txt compile.txt link.txt build.log \
    source/patch/{cuRamses/init_refine.f90,lagRamses/amr_index.h} unchanged.sha256 binary.sha256 >artifacts.sha256
echo G451_CAPPED_READER_L_BUILD_VERIFIED >COMPLETE
