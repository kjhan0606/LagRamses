#!/bin/bash
#SBATCH --job-name=rar-q-z99-full
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=12:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/qumond_z99_full_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/qumond_z99_full_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
parent=$base/analysis/q_camb_thermo_zoom99_1757360
pinned=de85b4ee7633fd9838d7aabde021126fb36fd5ff
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/qumond_z99_full.sbatch")
test -f "$parent/FAILED"
grep -Fq 'Dverk error -3:' "$parent/coarse_fixed.log"
cmp "$parent/probe.py" <(git -C "$repo" show "$pinned:provenance/tools/qumond_camb_thermo_probe.py")
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 2147483648
root=$base/analysis/qumond_z99_full_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo "Diagnostic CAMB only, no GRAFIC output or RAMSES dumps, free_bytes=$free" > output_policy.txt
cp "$parent/probe.py" .
sha256sum "$parent"/{probe.py,coarse_fixed.log,output_policy.txt,rar_revision.txt} > parents.sha256
cp -a /home/kjhan/BackUP/rar/build/camb_v165_l512_source source
eq=source/fortran/equations.f90
sha256sum -c --status <<'HASHES'
1261d146d1e1c2899a6fc6a48a1bf1f9d646a97653003eee9f0c9af6f1922360  source/fortran/equations.f90
6075ccb44484417d13958e46d07c05fd89a93ea56ce799c32e65714ad92baed8  source/fortran/subroutines.f90
1d2012001bfb9f69e7fa36eb9aaa1af56e6469e16e1a4fa3ce1da10ac0e69311  source/fortran/cmbmain.f90
HASHES
sed -i 's/integer, parameter :: max_l_evolve = 256 /integer, parameter :: max_l_evolve = 512 /' "$eq"
cmp "$eq" "$base/builds/camb_l512_1269774/$eq"
py=/home/kjhan/miniconda3/bin/python3
# Keep only the scalar restart and trace in equations. The complete
# TransferOut loop is the original CAMB code from the pristine source.
prev=$base/analysis/qumond_tc_1757398
(cd "$prev"
    grep -Fxq SPARSE_RESTART_ONLY COMPLETE
    echo "5b6c83b8ec298a55f075f6edd4ce8ec891939d0437ddea006a13608c6ea023a1  artifacts.sha256" |sha256sum -c --status
    sha256sum -c --status artifacts.sha256 binaries.sha256)
cp "$prev"/summary.txt sparse.txt
cp "$prev/$eq" "$eq"
main=source/fortran/cmbmain.f90
cmp "$main" "$base/builds/camb_l512_1269774/$main"
diff -u "$base/builds/camb_l512_1269774/$eq" "$eq" > restart.patch || test "$?" = 1
cp "$base/initial_conditions/lcdm_g434_enclosing_z99_1746560/200/transfer_z99.dat" lcdm_z99.dat
sha256sum -c --status <<'HASHES'
10def6f780ab7b43b103d3d9c67753965a4b7e52eadb236c888cb0c66d61bfc3  source/fortran/equations.f90
fe6282a9c192146ce1dcea1fe8f682c5b1b325b0eacf27ceccc8e509242cb6b3  lcdm_z99.dat
035e2e34ed35239e335abebc4feb2e1eb483573e2ad254c2f850708c835c19fa  sparse.txt
HASHES
export RAR_TC_HMIN=1e-9
echo "z99 full diagnostic, hmin=$RAR_TC_HMIN Mpc after tight coupling for transfer-only modes, 256 MiB budget" >> output_policy.txt
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 OMP_DYNAMIC=FALSE OMP_PROC_BIND=close OMP_PLACES=cores
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1 PYTHONPATH="$root/source"
gfortran --version > compiler.txt
(cd source && srun --mpi=pmi2 --cpu-bind=cores env -u LD_LIBRARY_PATH "$py" setup.py make > ../build.log 2>&1)
grep -aFq RAR_DVERK_V1 source/camb/camblib.so
env -u LD_LIBRARY_PATH "$py" -c 'import camb; print(camb.__file__)' |grep -Fx "$root/source/camb/__init__.py" > import.log
sha256sum "$main" "$eq" source/camb/camblib.so > binaries.sha256
if grep -aFq RAR_SPARSE_DONE source/camb/camblib.so; then exit 4; fi
sha256sum job.sbatch revision.txt parents.sha256 output_policy.txt probe.py restart.patch compiler.txt binaries.sha256 import.log sparse.txt lcdm_z99.dat > inputs.sha256
for case in coarse_fixed fine fine_tighter; do
    srun --mpi=pmi2 --cpu-bind=cores env -u LD_LIBRARY_PATH "$py" probe.py --profile zoom99 solve "$case" "$case" > "$case.log" 2>&1
    grep -q RAR_SWITCH "$case.log"
    if grep -Eq 'RAR_DVERK_V1|RAR_SPARSE_DONE' "$case.log";then exit 5;fi
    test -s "$case/samples.npz"
    test "$(du -sb "$root"|cut -f1)" -lt 268435456
    if [[ $case == coarse_fixed ]]; then
        "$py" -EB - <<'CHECK' > sparse_check.txt
import numpy as np
ref=np.loadtxt('sparse.txt',skiprows=1)
assert ref.shape==(5,6)
ix=ref[:,0].astype(int)-1
with np.load('coarse_fixed/samples.npz') as arr:
    assert arr['redshift'].item()==99.
    np.testing.assert_allclose(arr['q_Mpc_inv'][ix],ref[:,1],rtol=1.e-12,atol=0.)
    # Allow single-precision rounding differences between sparse and full builds.
    np.testing.assert_allclose(arr['transfer'][ix],ref[:,2:4],rtol=1.e-5,atol=0.)
    print('max_relative_difference',np.max(np.abs(arr['transfer'][ix]/ref[:,2:4]-1)))
CHECK
    fi
    sha256sum "$case.log" "$case/settings.json" "$case/samples.npz" > "$case.sha256"
done
srun --mpi=pmi2 --cpu-bind=cores env -u LD_LIBRARY_PATH "$py" probe.py --profile zoom99 compare .
sha256sum -c --status inputs.sha256 binaries.sha256 parents.sha256 coarse_fixed.sha256 fine.sha256 fine_tighter.sha256
sha256sum inputs.sha256 sparse_check.txt coarse_fixed.sha256 fine.sha256 fine_tighter.sha256 comparison.json > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo Z99_TRANSFER_DIAGNOSTIC_ONLY > COMPLETE
