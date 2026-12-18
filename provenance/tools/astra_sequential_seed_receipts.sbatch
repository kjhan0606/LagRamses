#!/bin/bash
#SBATCH --job-name=rar-seq-receipts
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=3G
#SBATCH --time=00:06:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/astra_sequential_seed_receipts_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/astra_sequential_seed_receipts_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/astra_sequential_seed_receipts.sbatch")
out=$base/analysis/astra_sequential_seed_receipts_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
test "$(df -B1 --output=avail .|tail -1)" -gt 134217728
echo 'Read-only inventory audit of 1781748 and 1781760, 64 MiB budget, no new simulation or dumps.' > policy.txt
ln -s "$base/runs/astra_sequential_seed_run_1781748" run
ln -s "$base/analysis/astra_sequential_seed_edges_1781760" edges
(cd run; grep -Fxq SEQUENTIAL_SEED_RESTART_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256 full.sha256 inputs.sha256)
(cd edges; grep -Fxq EXTRACTED_SELECTION_MPI_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256)
sha256sum run/artifacts.sha256 edges/artifacts.sha256 > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -IsB - > report.json <<'PY'
from pathlib import Path
import sys,json,re
import numpy as np
import h5py
sys.path.insert(0,str(Path('run/tests').resolve()))
from check_qumond_cosmo_step import records
close=np.testing.assert_allclose
report={}
for mode in ('continuous','serial','resume'):
    base=Path('run')/mode
    ranks=[p.read_text() for p in sorted(base.glob('rank_*.log'))]
    acc=np.concatenate([records(text,'RAR_NATIVE_SINK_ACCRETION_V1',52) for text in ranks])
    commits=np.concatenate([records(text,'RAR_AGN_COMMIT_V1',28) for text in ranks])
    before=records(ranks[0],'RAR_NATIVE_SINK_INVENTORY_V1before_feedback',13)
    after=records(ranks[0],'RAR_NATIVE_SINK_INVENTORY_V1after_feedback',13)
    np.testing.assert_array_equal(before[:,2],after[:,2])
    counts=[0,0,0,1,2,2,2,2]
    np.testing.assert_array_equal(before[:,2],counts[-len(before):])
    gain=after[:,7]-before[:,7]
    assert gain.sum()>0
    close(commits[:,7].sum(),gain.sum(),rtol=1e-8,atol=1e-20)
    close(commits[:,13].sum(),gain.sum(),rtol=1e-8,atol=1e-20)
    if mode!='resume':
        assert gain[3]>0 and not np.any(gain[:3])
    net=np.array([[acc[(acc[:,0]==i)&(acc[:,3]==k),8].sum() for k in [1,2]] for i in range(8)])
    if mode!='resume':
        assert net[3,0]>0 and net[3,1]==0 and net[4,1]>0
        born=records(ranks[0],'RAR_SEQUENTIAL_SEED_V1',5)
        np.testing.assert_array_equal(born[:,3],[1,2])
        mass=born[:,4]
    else:
        with h5py.File('run/continuous/output_00001/data_00001.h5') as f:
            mass=f['sinks/msink'][:]
    for k in [1,2]:
        if mode=='serial' or (mode=='resume' and k==1):continue
        with h5py.File(base/f'output_{k:05}/data_{k:05}.h5') as f:
            close(mass+net[:4*k].sum(axis=0),f['sinks/msink'][:],atol=2e-21,rtol=1e-11)
            if k==1:
                gas=re.sub(r'RAR_GLOBAL_INVENTORY_V1\s*','RAR_GLOBAL_INVENTORY_V1',ranks[0])
                b=records(gas,'RAR_GLOBAL_INVENTORY_V1before_native_seed',34)[3,4:7]
                a=records(gas,'RAR_GLOBAL_INVENTORY_V1after_native_seed',34)[3,4:7]
                p=mass[1]*np.array([f[f'sinks/vsink_{j}'][1] for j in (1,2,3)])
                close(b-a,p,rtol=1e-7,atol=2e-18)
                report['seed2_momentum_error']=float(max(abs(b-a-p)))
    report[mode]=dict(net_per_id=net.tolist(),agn_commits=len(commits),heat=gain.tolist(),total_heat=gain.sum())
close(report['continuous']['net_per_id'],report['serial']['net_per_id'],rtol=1e-7,atol=1e-21)
close(report['continuous']['heat'],report['serial']['heat'],rtol=1e-7,atol=1e-20)
print(json.dumps(report,indent=2,allow_nan=False))
PY
sha256sum job.sbatch revision.txt policy.txt inputs.sha256 report.json > artifacts.sha256
echo SEQUENTIAL_SEED_RECEIPTS_VERIFIED > COMPLETE
