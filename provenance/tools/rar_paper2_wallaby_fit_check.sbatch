#!/bin/bash
#SBATCH --job-name=rar-p2-fit-check
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_fit_check_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_fit_check_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_paper2_wallaby_fit_check.sbatch")
src=$base/rar_p2_wallaby_fit_1774049
(cd "$src";grep -Fxq DR1_FIT_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256)
mkdir "$base/rar_p2_fit_check_$SLURM_JOB_ID"
cd "$base/rar_p2_fit_check_$SLURM_JOB_ID"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
sha256sum job.sbatch revision.txt "$src"/{scores.csv,group_logs.npz,recovery.csv,checks.csv} > inputs.sha256
env -u LD_LIBRARY_PATH OPENBLAS_NUM_THREADS=1 /home/kjhan/miniconda3/bin/python -B - "$src" <<'PY' > summary.txt
import csv,sys
from pathlib import Path
import numpy as np
src=Path(sys.argv[1])
def read(name):
    with (src/name).open() as f:
        return list(csv.DictReader(f))
g=np.load(src/"group_logs.npz")
assert len(g.files)==5
labels=["constant_sfr_broad","broad_formed_mass"]
scores=read("scores.csv")
assert len(scores)==96
with open("contrast.csv","x") as f:
    writer=csv.writer(f,lineterminator="\n")
    writer.writerow(["omit","prior","points","original_correct","straight_source_agreement","gain","straight_q_fraction","changed_vs_two"])
    for skip in ["none",*g.files]:
        x=sum(g[k] for k in g.files if k!=skip)
        mixed=np.logaddexp(x[...,0,:],x[...,1,:])
        margin=mixed[...,0,:]-mixed[...,1,:]
        assert margin.shape==(2,2,2,2,768) and np.isfinite(margin).all()
        for j in range(2):
            for p,prior in enumerate(labels):
                q=margin[j,:,p]>0
                for c in range(2):
                    for b in range(2):
                        subset=[r for r in scores if r["omitted"]==skip and r["prior"]==prior and
                          int(r["points"])==2*(j+1) and r["case"]==("original","straight")[c] and
                          r["source"]==("qumond","nfw")[b]]
                        assert len(subset)==1 and int(subset[0]["choose_q"])==q[c,b].sum()
                agree=q==np.array([True,False])[None,:,None]
                a,b=agree.mean(axis=(1,2))
                writer.writerow([skip,prior,2*(j+1),a,b,a-b,q[1].mean(),
                     np.mean(q[0]!=(margin[0,0,p]>0))])
rec=read("recovery.csv")
assert len(rec)==48
for k in ("inner","outer"):
    for metric in ("median_abs_error","coverage90","outside","median_ess"):
        a=np.array([float(r[metric]) for r in rec if r["endpoint"]==k])
        assert np.isfinite(a).all()
        print(k,metric,"min median max",a.min(),np.median(a),a.max())
for j in range(6):
    v=[float(r["max_unsupported"]) for r in read("checks.csv") if int(r["block"])==j]
    assert len(v)==24
    print("block",j,"max unsupported",max(v))
PY
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 revision.txt job.sbatch contrast.csv summary.txt > artifacts.sha256
echo DR1_FIT_CHECK_VERIFIED > COMPLETE
