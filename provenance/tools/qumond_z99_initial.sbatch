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
"$py" -EB - "$main" <<'PATCH'
from pathlib import Path
import sys
p=Path(sys.argv[1])
src=p.read_text()
anchor='    ind=1\n    call initial(EV,y, tau)\n'
start=src.index('    subroutine GetTransfer(EV,tau)\n')
end=src.index('    end subroutine GetTransfer\n',start)
assert src[start:end].count(anchor)==1
change="""    ind=1
    if (EV%TransferOnly) then
        block
            character(32) :: opt
            call get_environment_variable('RAR_INIT_HMIN',opt)
            c(1:9)=0._dl
            read(opt,*) c(3)
            if (c(3)<=0._dl.or.c(3)>1.e-8_dl) error stop 'invalid initial hmin'
            ind=2
            write(*,'(A,1X,I0,4(1X,ES25.16E3))') 'RAR_INIT',EV%q_ix,EV%q,tau,c(3),atol
        end block
    end if
    call initial(EV,y, tau)
"""
src=src[:start]+src[start:end].replace(anchor,change)+src[end:]
p.write_text(src)
Path('full.f90').write_text(src)
def insert(file, anchor, addition):
    path=Path(file)
    src=path.read_text()
    assert src.count(anchor)==1
    path.write_text(src.replace(anchor,anchor+addition))
insert(sys.argv[1],"    do q_ix=State%MT%num_q_trans, n_source_points+1, -1\n","""        if (.not.any(q_ix == [3700,4800,4944,4945,4976,4977,4978])) cycle
""")
insert(sys.argv[1],"        call GetTransfer(EV, tau)\n","""        if (global_error_flag==0) then
            write(*,'(A,1X,I0,3(1X,ES25.16E3))') 'RAR_SAMPLE',q_ix,EV%q, &
              State%MT%TransferData(3,q_ix,1),State%MT%TransferData(12,q_ix,1)
            flush(6)
        end if
""")
# Never return a partially populated transfer array to any consumer.
p=Path(sys.argv[1])
src=p.read_text()
needle="    end subroutine TransferOut\n"
assert src.count(needle)==1
p.write_text(src.replace(needle,"""    if (global_error_flag/=0) error stop 2
    write(*,*) 'RAR_SPARSE_DONE'
    stop
""" + needle))
PATCH
diff -u "$parent/$main" full.f90 > initial.patch || test "$?" = 1
diff -u full.f90 "$main" > sparse.patch || test "$?" = 1
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 OMP_DYNAMIC=FALSE OMP_PROC_BIND=close OMP_PLACES=cores
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1 PYTHONPATH="$root/source"
gfortran --version > compiler.txt
(cd source && srun --mpi=pmi2 --cpu-bind=cores env -u LD_LIBRARY_PATH "$py" setup.py make > ../build.log 2>&1)
grep -aFq RAR_DVERK_V1 source/camb/camblib.so
env -u LD_LIBRARY_PATH "$py" -c 'import camb; print(camb.__file__)' |grep -Fx "$root/source/camb/__init__.py" > import.log
sha256sum "$main" "$eq" source/camb/camblib.so > sparse_build.sha256
for h in 1e-9 1e-10; do
    export RAR_INIT_HMIN="$h"
    srun --mpi=pmi2 --cpu-bind=cores env -u LD_LIBRARY_PATH "$py" probe.py --profile zoom99 solve fine_tighter "test_$h" > "test_$h.log" 2>&1
    grep -Fq RAR_SPARSE_DONE "test_$h.log"
    if grep -Fq RAR_DVERK_V1 "test_$h.log";then exit 3;fi
    test ! -e "test_$h/samples.npz"
done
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
assert a[4944][0]<edge<a[4945][0]
print('ix k density velocity abs_diff_density abs_diff_velocity')
for i,(k,d,v) in sorted(a.items()):
    assert b[i][0]==k
    for x,y in zip((d,v),b[i][1:]):
        assert math.isclose(x,y,rel_tol=1.e-5,abs_tol=1.e-25)
    print(i,k,d,v,abs(d-b[i][1]),abs(v-b[i][2]))
CHECK
sha256sum -c --status sparse_build.sha256
cp full.f90 "$main"
(cd source && srun --mpi=pmi2 --cpu-bind=cores env -u LD_LIBRARY_PATH "$py" setup.py make > ../rebuild.log 2>&1)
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
