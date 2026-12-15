#!/bin/bash
#SBATCH --job-name=rar-q-dverk
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/qumond_dverk_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/qumond_dverk_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
parent=$base/analysis/q_camb_thermo_zoom99_1757360
pinned=de85b4ee7633fd9838d7aabde021126fb36fd5ff
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/qumond_dverk.sbatch")
test -f "$parent/FAILED"
grep -Fq 'Dverk error -3:' "$parent/coarse_fixed.log"
cmp "$parent/probe.py" <(git -C "$repo" show "$pinned:provenance/tools/qumond_camb_thermo_probe.py")
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 2147483648
root=$base/analysis/qumond_dverk_${SLURM_JOB_ID:?}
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
"$py" -EB - "$eq" <<'PATCH'
from pathlib import Path
import sys
p=Path(sys.argv[1])
s=p.read_text()
anchor="    if (ind==-3) then\n"
assert s.count(anchor)==1
s=s.replace(anchor,anchor+"""        ! Only on DVERK failure, log the largest weighted component before the original error path.
        block
        integer :: n, bad
        n=EV%ScalEqsToPropagate
        bad=maxloc(abs(w(1:n,2))/max(1._dl,abs(y(1:n))),dim=1)
        write(*,'(A,1X,L1,4(1X,I0),13(1X,ES25.16E3))') 'RAR_DVERK_V1', EV%TransferOnly,EV%q_ix,n,EV%nvar,bad, &
          EV%q,tau,tauend,tol1,c(1),c(12),c(13),c(14),c(19),y(bad),w(bad,2),c(22),c(23)
        end block
""")
p.write_text(s)
PATCH
diff -u "$base/builds/camb_l512_1269774/$eq" "$eq" > diagnostic.patch || test "$?" = 1
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 OMP_DYNAMIC=FALSE OMP_PROC_BIND=close OMP_PLACES=cores
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1 PYTHONPATH="$root/source"
gfortran --version > compiler.txt
(cd source && srun --mpi=pmi2 --cpu-bind=cores env -u LD_LIBRARY_PATH "$py" setup.py make > ../build.log 2>&1)
grep -aFq RAR_DVERK_V1 source/camb/camblib.so
env -u LD_LIBRARY_PATH "$py" -c 'import camb; print(camb.__file__)' |grep -Fx "$root/source/camb/__init__.py" > import.log
sha256sum "$eq" source/camb/camblib.so > binaries.sha256
printf 'transfer_only q_index propagated nvar worst_component q tau tauend tolerance weight_type weighted_norm hmin hmag estimate y_worst local_estimate accepted consecutive_rejects\n' > columns.txt
rc=0
srun --mpi=pmi2 --cpu-bind=cores env -u LD_LIBRARY_PATH "$py" probe.py --profile zoom99 solve coarse_fixed replay > replay.log 2>&1 || rc=$?
echo "$rc" > solver_exit.txt
if [[ $rc != 0 ]]; then
    grep -Fq 'Dverk error -3:' replay.log
    grep -F 'RAR_DVERK_V1' replay.log > rows.txt
    result=DVERK_FAILURE_REPRODUCED
else
    test -s replay/samples.npz
    echo 'failure absent' > rows.txt
    result=DVERK_FAILURE_NOT_REPRODUCED
fi
sha256sum -c --status parents.sha256 binaries.sha256
sha256sum job.sbatch revision.txt parents.sha256 output_policy.txt probe.py diagnostic.patch compiler.txt binaries.sha256 import.log columns.txt rows.txt solver_exit.txt replay.log > artifacts.sha256
echo "$result" > COMPLETE
