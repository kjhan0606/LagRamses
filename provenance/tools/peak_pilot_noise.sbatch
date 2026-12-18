#!/bin/bash
#SBATCH --job-name=rar-l13-noise
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_pilot_noise_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_pilot_noise_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_pilot_noise.sbatch")
out=$base/analysis/peak_pilot_noise_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
ln -s "$base/initial_conditions/peak_pilot_l13_1775518" deep
ln -s "$base/initial_conditions/peak_pilot_zoom_1775366" old
for d in deep old; do
    (cd "$d";test -s COMPLETE;sha256sum --strict --status -c artifacts.sha256
     grep -E '  q/work/(wnoise_00(09|10).bin|music.conf_log.txt)$' products.sha256 | sha256sum --strict --status -c -)
done
sha256sum {deep,old}/{summary.json,q/work/{wnoise_00{09,10}.bin,music.conf_log.txt}} > inputs.sha256
export OPENBLAS_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -sB - <<'PY' > summary.json
from pathlib import Path
import json,re
import numpy as np

def load(root,level):
    folder = Path(root,"q/work")
    log = (folder/"music.conf_log.txt").read_text()
    origin = np.zeros(3,dtype=int)
    for k in range(9,level+1):
        block = log.split(f"Performing noise convolution on level {k:3d}...")[1]
        def vec(name):
            match = re.search(name+r"\s*=\(([^)]+)\)",block[:300])
            return np.fromstring(match[1],sep=",",dtype=int)
        origin = 2*(origin+vec("offset"))
        size = vec("size")
    with (folder/f"wnoise_{level:04d}.bin").open("rb") as f:
        shape = np.fromfile(f,"<i4",3)
        np.testing.assert_array_equal(shape,2*size)
        values = np.fromfile(f,"<f8").reshape(tuple(shape))
    assert np.isfinite(values).all()
    return origin-size//2,values

results = {}
for lev in (9,10):
    a,x = load("old",lev)
    b,y = load("deep",lev)
    np.testing.assert_array_equal(2*a+x.shape,2*b+y.shape)
    c = a-b
    assert (c>0).all()
    y = y[tuple(slice(i,-i) for i in c)]
    assert x.shape == y.shape
    report = dict(crop=c.tolist())
    for label,start in (("overlap",0),("central",x.shape[0]//4)):
        window = (slice(start,len(x)-start),)*3
        u,v = x[window],y[window]
        report[label] = dict(cells=u.size,identical=bool(np.array_equal(u,v)),
                             correlation=float(np.corrcoef(u.ravel(),v.ravel())[0,1]),
                             relative_rms=float(np.linalg.norm(u-v)/np.linalg.norm(u)))
    results[lev] = report
print(json.dumps(results,indent=2,allow_nan=False))
PY
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 job.sbatch revision.txt summary.json > artifacts.sha256
echo PILOT_NOISE_MEASURED > COMPLETE
