#!/bin/bash
#SBATCH --job-name=rar-wide-resume
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_wide_resume_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_wide_resume_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_wide_resume.sbatch")
prior=$base/runs/rar_hilbert_restore_1763964
build=$base/builds/peak_morton_1775113
out=$base/runs/peak_wide_resume_b1775113
cd "$out"
mkdir claimed
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo "$SLURM_JOB_ID" > jobid.txt
(cd "$build";grep -Fxq WIDE_BUILD_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256)
(cd "$prior";grep -Fxq HILBERT_STREAMING_CHECKPOINT_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256)
cmp "$prior/job.sbatch" <(git -C "$repo" show dc1f2173e99278085301d8cc63d55900778cd057:provenance/tools/rar_hilbert_restore.sbatch)
cmp "$prior/resume/effective.nml" resume/effective.nml
echo '4601302273e5e165e70e3a2c3c25aa33279c54b75b406f1312e9b36c5dcbba8a  resume/effective.nml'|sha256sum -c -
free=$(df -B1 --output=avail .|tail -1)
test "$free" -gt 268435456
echo "$out/resume/effective.nml noutput=1 aout=1.1 tout=1e100 foutput=8 fbackup=1e9. One new step-8 snapshot <=64 MiB. No backup. Budget 256 MiB. Available $free bytes." > policy.txt
mkdir resume/output_00001 ssp tests
cp "$prior"/continuous/output_00001/* resume/output_00001/
cp "$prior"/ssp/* ssp/
cp "$prior"/tests/{check_qumond_cosmo_step,check_grafic_zoom_reader}.py tests/
ln -s "$prior/continuous" continuous
for level in 3 4 5;do ln -s "$prior/ic$level" "ic$level";done
cmp continuous/output_00001/data_00001.h5 resume/output_00001/data_00001.h5
sed -n '81,88p;125,142p' "$prior/job.sbatch" > environment.sh
sed -n '170,/^PY$/p' "$prior/job.sbatch" |sed '$d' > check.py
model=zoom-tracer
source ./environment.sh
export RAR_HDF5_PRESERVE_HILBERT=1
sha256sum job.sbatch revision.txt jobid.txt environment.sh policy.txt check.py tests/*.py ssp/* resume/effective.nml resume/output_00001/* "$build/source/bin/ramses_final3d" "$prior/artifacts.sha256" > inputs.sha256
(
 cd resume
 srun --mpi=pmi2 --cpu-bind=cores --output='rank_%t.log' --error='rank_%t.log' "$build/source/bin/ramses_final3d" effective.nml > launcher.log 2>&1
 cp rank_0.log run.log
 grep -Fq 'Run completed' run.log
 grep -Fq 'HDF5: streaming restore with saved Hilbert ownership' run.log
 grep -Fq RAR_QUMOND_RESTART_CLOCK_V1 run.log
 test "$(grep -c RAR_QUMOND_EVOLVE_END_V1 run.log)" -eq 5
 if grep -Eiq 'failed to converge|NaN/Inf detected|ERROR:|FATAL:|MPI_ABORT' rank_*.log; then exit 1;fi
 test "$(echo output_*)" = 'output_00001 output_00002'
 if compgen -G 'backup_*' >/dev/null;then exit 1;fi
 test -f output_00002/COMPLETE
 test "$(stat -c %s output_00002/data_00002.h5)" -le 67108864
)
env -u LD_LIBRARY_PATH "$python" -sB check.py zoom-tracer 4 > summary.json
env -u LD_LIBRARY_PATH "$python" -sB - <<'PY' > gravity.json
import h5py,numpy as np,json
from contextlib import ExitStack
with ExitStack() as stack:
    files=[stack.enter_context(h5py.File(k+'/output_00002/data_00002.h5','r')) for k in ('continuous','resume')]
    assert set(files[0]['gravity'])==set(files[1]['gravity'])
    result={}
    for level in files[0]['gravity']:
        if int(level.split('_')[-1])<3:continue
        mesh=[h['amr'][level] for h in files]
        orders=[np.lexsort([g[f'xg_{i}'][:] for i in (3,2,1)]) for g in mesh]
        np.testing.assert_array_equal(*(g['son_flag'][:].reshape(-1,8)[idx] for g,idx in zip(mesh,orders)))
        for field in ['phi','f_1','f_2','f_3']:
            a,b=[h['gravity'][level][field][:].reshape(-1,8)[idx] for h,idx in zip(files,orders)]
            assert np.isfinite([a,b]).all()
            result[level+'/'+field]=float(np.max(abs(a-b))/max(np.max(abs(a)),1e-30))
    print(json.dumps(result,indent=2))
    assert len(result)>=8 and max(result.values())<=5e-8
PY
sha256sum -c --strict --status inputs.sha256
sha256sum job.sbatch jobid.txt revision.txt inputs.sha256 environment.sh check.py policy.txt resume/effective.nml resume/run.log resume/output_00002/data_00002.h5 summary.json gravity.json > artifacts.sha256
echo WIDE_RESTART_VERIFIED > COMPLETE
