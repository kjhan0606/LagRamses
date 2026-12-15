#!/bin/bash
#SBATCH --job-name=rar-q-child
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/qumond_seed_eint_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/qumond_seed_eint_%j.err
set -Eeuo pipefail
base=/gpfs/kjhan/RAR_QUMOND
cd "$base/runs/qumond_seed_1753155/off"
sha256sum gas_regrid_00002_{before,after}.tsv
export OPENBLAS_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -B - <<'PY'
import numpy as np
before=set()
for phase in ("before","after"):
    data=np.loadtxt("gas_regrid_00002_"+phase+".tsv")
    keys=list(map(tuple,data[:,:4].astype(int)))
    u=data[:,4:]
    internal=u[:,4]-(u[:,1:4]**2).sum(axis=1)/(2*u[:,0])
    if not np.isfinite(internal).all() or np.any(u[:,0]<=0):
        raise ValueError("Invalid input")
    invalid=[keys[i] for i in np.flatnonzero(internal<=0)]
    print(phase,len(keys),"min_eint",float(internal.min()),"nonpositive",len(invalid))
    if phase=="before":
        if invalid:
            raise ValueError("Earlier gas already invalid")
        before=set(keys)
    else:
        children=[key for key in invalid if (key[0]-1,*(x//2 for x in key[1:])) in before]
        print("nonpositive newly refined children",len(children))
        if not children or len(children)!=len(invalid):
            raise ValueError("Failure is not exclusive to new children")
PY
