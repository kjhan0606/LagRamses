#!/bin/bash
#SBATCH --job-name=rar-q-tc
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/qumond_tc_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/qumond_tc_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
parent=$base/analysis/q_camb_thermo_zoom99_1757360
pinned=de85b4ee7633fd9838d7aabde021126fb36fd5ff
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/qumond_tc.sbatch")
test -f "$parent/FAILED"
grep -Fq 'Dverk error -3:' "$parent/coarse_fixed.log"
cmp "$parent/probe.py" <(git -C "$repo" show "$pinned:provenance/tools/qumond_camb_thermo_probe.py")
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 2147483648
root=$base/analysis/qumond_tc_${SLURM_JOB_ID:?}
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
prev=$base/analysis/qumond_dverk_1757383
(cd "$prev"; grep -Fxq DVERK_FAILURE_REPRODUCED COMPLETE; sha256sum -c --status artifacts.sha256 binaries.sha256)
cmp "$prev/diagnostic.patch" <(git -C "$repo" show 0f0da9ad634b2655b259b7a321058b11015ef0a3:provenance/results/qumond_dverk_1757383/diagnostic.patch)
cp "$prev/$eq" "$eq"
echo "2744b1deab0e9dead3476c127978b68479936eea6ad2401c873975bc791f5e08  $eq" | sha256sum -c --status
main=source/fortran/cmbmain.f90
"$py" -EB - "$eq" "$main" <<'PATCH'
from pathlib import Path
import sys

def insert(file, anchor, addition):
    path=Path(file)
    src=path.read_text()
    assert src.count(anchor)==1
    path.write_text(src.replace(anchor,anchor+addition))

# DVERK option 3 only applies on restart at the photon-baryon switch.
# Keep the default norm, tolerance, all evolution equations and failure path.
insert(sys.argv[1],"            !Set up variables with their tight coupling values\n","""            if (EV%TransferOnly) then
                block
                    character(32) :: opt
                    call get_environment_variable('RAR_TC_HMIN',opt)
                    c(1:9)=0._dl
                    read(opt,*) c(3)
                    if (c(3)>0._dl) ind=2
                    write(*,'(A,1X,I0,4(1X,ES25.16E3))') 'RAR_SWITCH',EV%q_ix,EV%q,tau,c(3),tol1
                    flush(6)
                end block
            end if
""")
insert(sys.argv[2],"    do q_ix=State%MT%num_q_trans, n_source_points+1, -1\n","""        if (.not.any(q_ix == [2300,2850,2922,2923,2936])) cycle
""")
insert(sys.argv[2],"        call GetTransfer(EV, tau)\n","""        if (global_error_flag==0) then
            write(*,'(A,1X,I0,3(1X,ES25.16E3))') 'RAR_SAMPLE',q_ix,EV%q, &
              State%MT%TransferData(3,q_ix,1),State%MT%TransferData(12,q_ix,1)
            flush(6)
        end if
""")
# Never return a partially populated transfer array to any consumer.
p=Path(sys.argv[2])
src=p.read_text()
needle="    end subroutine TransferOut\n"
assert src.count(needle)==1
p.write_text(src.replace(needle,"""    if (global_error_flag/=0) error stop 2
    write(*,*) 'RAR_SPARSE_DONE'
    stop
""" + needle))
PATCH
diff -u "$prev/$eq" "$eq" > restart.patch || test "$?" = 1
diff -u "$prev/$main" "$main" >> restart.patch || test "$?" = 1
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 OMP_DYNAMIC=FALSE OMP_PROC_BIND=close OMP_PLACES=cores
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1 PYTHONPATH="$root/source"
gfortran --version > compiler.txt
(cd source && srun --mpi=pmi2 --cpu-bind=cores env -u LD_LIBRARY_PATH "$py" setup.py make > ../build.log 2>&1)
grep -aFq RAR_DVERK_V1 source/camb/camblib.so
env -u LD_LIBRARY_PATH "$py" -c 'import camb; print(camb.__file__)' |grep -Fx "$root/source/camb/__init__.py" > import.log
sha256sum "$main" "$eq" source/camb/camblib.so > binaries.sha256
printf 'RAR_SWITCH q_index k_Mpc_inv tau_Mpc hmin_Mpc tolerance\nRAR_SAMPLE q_index k_Mpc_inv delta_baryon v_newtonian_baryon\n' > columns.txt
for h in 1e-9 1e-10; do
    export RAR_TC_HMIN="$h"
    srun --mpi=pmi2 --cpu-bind=cores env -u LD_LIBRARY_PATH "$py" probe.py --profile zoom99 solve coarse_fixed "tc_$h" > "tc_$h.log" 2>&1
    grep -Fq RAR_SPARSE_DONE "tc_$h.log"
    ! grep -Fq RAR_DVERK_V1 "tc_$h.log" || exit 3
    test ! -e "tc_$h/samples.npz"
done
"$py" -EB - <<'CHECK' > summary.txt
import math
from pathlib import Path

def read(h):
    rows={}
    switch={}
    for line in Path("tc_"+h+".log").read_text().splitlines():
        fields=line.split()
        if fields and fields[0] in ("RAR_SWITCH","RAR_SAMPLE"):
            label,i,*rest=fields
            target=rows if label=="RAR_SAMPLE" else switch
            assert int(i) not in target
            target[int(i)]=tuple(map(float,rest))
    assert rows.keys()==switch.keys()=={2300,2850,2922,2923,2936}
    for i,(k,d,v) in sorted(rows.items()):
        q,t,f,tol=switch[i]
        assert all(map(math.isfinite,(d,v,t,k))) and t>0 and q==k and f==float(h)
        assert math.isclose(tol,1.8315638888734182e-10,rel_tol=1e-12)
    assert math.isclose(rows[2936][0],632.0298936540238,rel_tol=1e-11)
    assert math.isclose(switch[2936][1],1.4134762298355896,rel_tol=1e-11)
    edge=math.sqrt(3)*math.pi*4096/25*0.6736
    assert rows[2922][0]<edge<rows[2923][0]
    return rows
a,b=read('1e-9'),read('1e-10')
print("index k_Mpc_inv density velocity abs_diff_density abs_diff_velocity")
for i in sorted(a):
    k,d,v=a[i]
    assert k==b[i][0]
    print(i,k,d,v,abs(d-b[i][1]),abs(v-b[i][2]))
CHECK
sha256sum -c --status parents.sha256 binaries.sha256
sha256sum job.sbatch revision.txt parents.sha256 output_policy.txt probe.py restart.patch compiler.txt binaries.sha256 import.log columns.txt tc_*.log summary.txt > artifacts.sha256
echo SPARSE_RESTART_ONLY > COMPLETE
