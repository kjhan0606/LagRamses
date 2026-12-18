#!/bin/bash
#SBATCH --job-name=rar-disc-cdm
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_disc_cdm_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_disc_cdm_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
parent=$base/runs/peak_disc_mesh_1781723
root=$base/runs/peak_disc_cdm_${SLURM_JOB_ID:?}
script=$(realpath "$0")
if [[ ${1:-} == stage ]];then
    mkdir "$root"
    cd "$root"
    mkdir off on
    cp "$script" job.sbatch
    git -C "$repo" rev-parse HEAD > revision.txt
    cmp job.sbatch <(git -C "$repo" show "$(cat revision.txt):provenance/tools/peak_disc_cdm.sbatch")
    (cd "$parent";grep -Fxq RUNS_FINISHED COMPLETE;sha256sum --strict --status -c inputs.sha256 results.sha256)
    cp "$parent/ramses_final3d" .
    for m in off on;do
        sed -e '/nstepmax=4/a\ aexp_step_limit=0.000084' -e 's/ pic=.false./ pic=.true./' -e 's/use_mond=.true./use_mond=.false./' \
            -e 's/omega_m=0.0493017/omega_m=0.315/' -e 's/omega_l=0.9506983/omega_l=0.685/' \
            -e 's/nparttot=0/nparttot=4096/' -e 's/foutput=1000000000/foutput=3/' \
            -e '/gravity_type=0/a\ maxiter_fine=500' "$parent/$m/effective.nml" > "$m/effective.nml"
    done
    sha256sum job.sbatch revision.txt ramses_final3d */effective.nml "$parent"/ic3/* > inputs.sha256
    exit
fi
cd "$root"
trap 'touch FAILED' ERR
cmp "$0" job.sbatch
for attempt in {1..300};do test ! -e AUDITED || break; sleep 1;done
grep -Fxq "$SLURM_JOB_ID" AUDITED
sha256sum --strict --status -c inputs.sha256
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python=/home/kjhan/miniconda3/bin/python
"$python" -I - "$parent/ic3" > seed.txt <<'PY'
import sys,struct
from pathlib import Path
import numpy as np
ic=Path('ic3')
ic.mkdir()
for path in Path(sys.argv[1]).glob('ic_*'):
    data=bytearray(path.read_bytes())
    assert struct.unpack_from('<5i',data)[:4]==(48,8,8,8)
    assert np.isclose(struct.unpack_from('<f',data,48)[0],.0493017)
    struct.pack_into('<ff',data,36,.315,.685)
    (ic/path.name).write_bytes(data)
buf=(ic/'ic_deltab').read_bytes()
arr=np.frombuffer(buf,offset=56,dtype='<f4').reshape(8,66)
assert (arr[:,[0,-1]].copy().view('<i4')==256).all()
delta=arr[:,1:-1].reshape(8,8,8).astype(float)
K=np.array(np.meshgrid(*([np.fft.fftfreq(8,2)*2*np.pi]*3),indexing='ij'))
k2=np.sum(K*K,axis=0)
k2[0,0,0]=1
# Test-only growing displacement in Mpc. Drop unpaired Nyquist derivatives.
a=.02
vscale=67.36*np.sqrt(.315/a+.685*a*a)*(.315/(.315+.685*a**3))**.55
peak=0.
for name,k in zip('zyx',K):
    k=k.copy()
    k[np.abs(k)==np.pi/2]=0
    psi=np.fft.ifftn(1j*k*np.fft.fftn(delta)/k2).real
    print(name,psi.min(),psi.max(),vscale)
    peak=max(peak,float(np.max(np.abs(psi))))
    assert np.isfinite(psi).all()
    for field,factor in [('posc',.6736),('velc',vscale)]:
        out=arr.copy()
        out[:,1:-1]=(psi*factor).reshape(8,64)
        (ic/('ic_'+field+name)).write_bytes(buf[:56]+out.tobytes())
assert 0<peak<1
PY
sha256sum ic3/* > ic.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
for key in ${!RAR_@};do unset "$key";done
for m in off on;do
    (cd "$m";test ! -e run.log;srun --mpi=pmi2 --cpu-bind=cores ../ramses_final3d effective.nml > run.log 2>&1)
    grep -q 'Run completed' "$m/run.log"
    grep -q 'IC/namelist omega_b consistent' "$m/run.log"
    grep -q 'FFT direct solve DONE' "$m/run.log"
    grep -q 'FFTW3 CPU direct Poisson solver enabled' "$m/run.log"
    if grep -Ei 'Too many iterations in solve_cooling|ERROR in solve_cooling|failed to converge|\bnan\b|infinity|negative density' "$m/run.log";then exit 2;fi
    test "$(find "$m" -type d -name 'output_*' |wc -l)" = 1
    test -z "$(find "$m" -name 'backup_*')"
done
sha256sum --strict --status -c inputs.sha256 ic.sha256
sha256sum */run.log */output_*/*h5 > results.sha256
echo RUNS_FINISHED > COMPLETE
