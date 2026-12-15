#!/bin/bash
#SBATCH --job-name=rar-q-z99-init
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=06:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/qumond_z99_initial_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/qumond_z99_initial_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
parent=$base/analysis/qumond_z99_full_1757420
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/qumond_z99_initial.sbatch")
test -f "$parent/FAILED"
grep -q 'RAR_DVERK_V1 T 4978 ' "$parent/fine_tighter.log"
(cd "$parent"
 sha256sum -c --status <<'HASHES'
dc0ed0f4a2a7983eb3854ff33e568bd67f7e82a46b5f23cacea567672bca3354  inputs.sha256
c92dd4c42357da63318039c09952ccb066cf4181ebedd618e3f90e127d248f53  coarse_fixed.sha256
e130b66b5973d6d19c6a2f2519950e54db128521da00670b86ef4022f464b338  fine.sha256
HASHES
 sha256sum -c --status inputs.sha256 binaries.sha256 coarse_fixed.sha256 fine.sha256)
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 2147483648
root=$base/analysis/qumond_z99_initial_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo "Diagnostic CAMB only, no GRAFIC output or RAMSES dumps, free_bytes=$free" > output_policy.txt
cp "$parent/probe.py" .
sha256sum "$parent"/{inputs.sha256,coarse_fixed.sha256,fine.sha256,fine_tighter.log} > parents.sha256
cp -a "$parent"/{coarse_fixed,fine}{,.log,.sha256} .
cp "$parent/lcdm_z99.dat" .
cp -a /home/kjhan/BackUP/rar/build/camb_v165_l512_source source
main=source/fortran/cmbmain.f90
eq=source/fortran/equations.f90
cmp "$main" "$parent/$main"
cp "$parent/$eq" "$eq"
cmp source/fortran/subroutines.f90 "$parent/source/fortran/subroutines.f90"
py=/home/kjhan/miniconda3/bin/python3
export RAR_TC_HMIN=1e-9
echo 'Test DVERK hmin only at initial GetTransfer, then keep hmin=1e-9 Mpc at tight-coupling exit as in 1757420. 256 MiB reserved.' >> output_policy.txt
prior=$base/analysis/qumond_z99_initial_1758394
(cd "$prior"
 sha256sum --status -c <<'HASHES'
71565609a0c26ab218d26fa02a868f952146ad78e1f5c7fa20674d83b51aa208  test_1e-10.log
33bd4b081834651346bb6dfe8014eca2fe278f922b1688f1622ebdab51ba7180  test_1e-9.log
72afab3d5659c5a468886c7dccc7201b331820e7eb60b2b72e6d2d45c3364143  full.f90
5cc2d5ee2ce7e8369aa287face3c01b0f50296ef03da2e2851fce1a778d989c9  sparse_build.sha256
92d94a3aca04a172ec0a37618a1abe4af51de916b5f6b5a99a2894a4fb58affa  job.sbatch
HASHES
 sha256sum --status -c sparse_build.sha256)
cp "$prior"/{test_*.log,sparse_build.sha256,initial.patch,sparse.patch,full.f90} .
cmp "$eq" "$prior/$eq"
sha256sum "$prior"/{test_*.log,sparse_build.sha256,full.f90,job.sbatch} >> parents.sha256
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 OMP_DYNAMIC=FALSE OMP_PROC_BIND=close OMP_PLACES=cores
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1 PYTHONPATH="$root/source"
gfortran --version > compiler.txt
"$py" -EB - <<'CHECK' > sparse.txt
import math
from pathlib import Path
def read(h):
    data={k:{} for k in ("RAR_INIT","RAR_SWITCH","RAR_SAMPLE")}
    for line in Path("test_"+h+".log").read_text().splitlines():
        tok=line.split()
        if tok and tok[0] in data:
            rows=data[tok[0]]
            i=int(tok[1])
            assert i not in rows
            rows[i]=tuple(map(float,tok[2:]))
    for rows in data.values():
        assert set(rows)=={3700,4800,4944,4945,4976,4977,4978}
    for i,(k,d,v) in data['RAR_SAMPLE'].items():
        q,t,f,tol=data['RAR_INIT'][i]
        q1,t1,f1,tol1=data['RAR_SWITCH'][i]
        assert q==q1==k and f==float(h) and f1==1.e-9 and t1>t>0
        assert all(map(math.isfinite,[d,v,t,k])) and tol==tol1
        assert math.isclose(tol,6.7379469990854674e-11,rel_tol=1.e-12)
    return data['RAR_SAMPLE']
a,b=read('1e-9'),read('1e-10')
edge=math.sqrt(3)*math.pi*4096/25*.6736
# The fine grid has twice as many intervals in log k as coarse_fixed.
import numpy as np
with np.load('fine/samples.npz') as arr:
    ks = arr['q_Mpc_inv']
    for i in a:
        assert math.isclose(ks[i-1],a[i][0],rel_tol=1.e-12)
    assert ks[4945-1]<edge<ks[4946-1]
    assert math.isclose(ks[4946-1],600.7359236895757,rel_tol=1.e-11)
print('ix k density velocity abs_diff_density abs_diff_velocity')
for i,(k,d,v) in sorted(a.items()):
    assert b[i][0]==k
    for x,y in zip((d,v),b[i][1:]):
        assert math.isclose(x,y,rel_tol=1.e-5,abs_tol=1.e-25)
    print(i,k,d,v,abs(d-b[i][1]),abs(v-b[i][2]))
CHECK
cp full.f90 "$main"
(cd source && srun --mpi=pmi2 --cpu-bind=cores env -u LD_LIBRARY_PATH "$py" setup.py make > ../rebuild.log 2>&1)
env -u LD_LIBRARY_PATH "$py" -c 'import camb; print(camb.__file__)' |grep -Fx "$root/source/camb/__init__.py" > import.log
grep -aFq RAR_INIT source/camb/camblib.so
if grep -aFq RAR_SPARSE_DONE source/camb/camblib.so;then exit 4;fi
sha256sum "$main" "$eq" source/camb/camblib.so > binaries.sha256
sha256sum job.sbatch revision.txt parents.sha256 output_policy.txt probe.py initial.patch sparse.patch compiler.txt binaries.sha256 import.log sparse.txt sparse_build.sha256 test_*.log lcdm_z99.dat > inputs.sha256
export RAR_INIT_HMIN=1e-9
for case in fine_tighter; do
    srun --mpi=pmi2 --cpu-bind=cores env -u LD_LIBRARY_PATH "$py" probe.py --profile zoom99 solve "$case" "$case" > "$case.log" 2>&1
    grep -q RAR_SWITCH "$case.log"
    if grep -Eq 'RAR_DVERK_V1|RAR_SPARSE_DONE' "$case.log";then exit 5;fi
    test -s "$case/samples.npz"
    test "$(du -sb "$root"|cut -f1)" -lt 268435456
    if [[ $case == fine_tighter ]]; then
        "$py" -EB - <<'CHECK' > sparse_check.txt
import numpy as np
ref=np.loadtxt('sparse.txt',skiprows=1)
assert ref.shape==(7,6)
ix=ref[:,0].astype(int)-1
with np.load('fine_tighter/samples.npz') as arr:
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
