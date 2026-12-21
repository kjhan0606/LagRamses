#!/bin/bash
#SBATCH --job-name=rar-t14-probe-build
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_ellipsoid_build_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_ellipsoid_build_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/peak_ellipsoid_build.sbatch)
out=$base/builds/peak_ellipsoid_build_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >"$out/FAILED"' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 4294967296
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Two isolated L14 CPU diagnostics. No simulation. Allowance 2 GiB.' >policy.txt
show tools/peak_ellipsoid_probe.f90 >probe.f90
show tools/peak_ellipsoid_build.py >relink.py
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1
mpiifx --version >compiler.txt
q=$base/builds/astra_sequential_seed_build_1782859
l=$base/builds/peak_tier_floorbuild_1800279
cmp "$l/artifacts.sha256" <(show results/peak_tier_floorbuild_1800279/artifacts.sha256)
(cd "$l";grep -Fxq TIER_FLOOR_LINK_VERIFIED COMPLETE
 sha256sum --strict --status -c artifacts.sha256 products.sha256)
(cd "$q";grep -Fxq DUAL_BIRTH_BUILD_VERIFIED COMPLETE
 grep -Fxq c457998ace4241202918e62e8348244ed976f9fa revision.txt
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256 objects.sha256)
echo "3ca75dc6d5ce5e2081f82a9b12ec4dfbac16447bd3d6a1366fd566f32d012e1f  $q/source/bin/ramses_final3d" |sha256sum --strict --status -c -
for b in l q;do
    mkdir "$b"
    (cd "$b"
     /home/kjhan/miniconda3/bin/python -IB ../relink.py "$b" "${!b}" >build.log 2>&1
     grep -aFq RAR_INITIAL_FORCE_SAMPLE_V1 ramses_final3d
     sha256sum --strict --status -c objects.sha256)
done
sha256sum {l,q}/{original,amr_step.jaehyun.f90,amr_step.jaehyun.o,ramses_final3d} >products.sha256
sha256sum job.sbatch revision.txt compiler.txt policy.txt {l,q}/{build.log,objects.sha256} products.sha256 probe.f90 relink.py >artifacts.sha256
echo TIER_SAMPLE_LINK_VERIFIED >COMPLETE
