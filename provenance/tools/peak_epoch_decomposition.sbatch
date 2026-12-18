#!/bin/bash
#SBATCH --job-name=rar-force-split
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_epoch_decomposition_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_epoch_decomposition_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
out=$base/analysis/peak_epoch_decomposition_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'touch FAILED' ERR
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_epoch_decomposition.sbatch")
cp "$0" job.sbatch
echo "$1" > revision.txt
[[ $2 =~ ^[0-9]+$ ]]
for branch in n q;do
    id=$2; run=nepoch_minmod_1774584
    if [[ $branch == q ]];then id=1775951;run=qepoch_minmod_1774530;fi
    d=$base/analysis/peak_epoch_tidal_$id
    root=$base/runs/peak_parent_$run
    (cd "$d";grep -Fxq EPOCH_TIDAL_VERIFIED COMPLETE;grep -Fxq "$root" origin.txt;sha256sum --strict --status -c artifacts.sha256)
    cmp "$root/summary.json" "$d/epoch.json"
    cp "$d/sites.tsv" "$branch.tsv"
    cp "$d/summary.json" "$branch.json"
    cp "$root/effective.nml" "$branch.nml"
    grep -E '  (ramses_final3d|ic8/ic_.*|ssp/.*)$' "$root/inputs.sha256" > "$branch.sha256"
    grep -q '  ic8/ic_deltab$' "$branch.sha256"
    grep -q '  ramses_final3d$' "$branch.sha256"
    cp "$d/pilot.tsv" "$branch.pilot"
    cp "$d/revision.txt" "$branch.rev"
done
cmp q.rev n.rev;cmp q.pilot n.pilot;cmp q.sha256 n.sha256
cmp q.nml <(sed 's/^ use_mond=.false.$/ use_mond=.true./' n.nml)
sha256sum ?.tsv ?.json ?.nml ?.sha256 ?.pilot ?.rev > inputs.sha256
env -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -IsB - <<'PY'
import csv,json,math
q,n=[json.load(open(k+".json")) for k in "qn"]
assert q["aexp"]==n["aexp"] and q["a0_code"]==n["a0_code"]
assert q["source"]=="q" and n["source"]=="n"
def rows(k):
    data=list(csv.DictReader(open(k+".tsv"),delimiter="\t"))
    assert len(data)==12
    return {(r["site"],r["radius"]):r for r in data}
a,b=rows("q"),rows("n")
assert a.keys()==b.keys() and len(a)==12
with open("split.tsv","x") as f:
    w=csv.writer(f,delimiter="\t",lineterminator="\n")
    w.writerow("site radius total gravity_at_q_density density_under_newton gravity_at_n_density density_under_qumond".split())
    def record(site,r,qq,nq,qn,nn):
        assert all(math.isfinite(x) and x>0 for x in (qq,nq,qn,nn))
        assert math.isclose(qq/nn,qq/nq*(nq/nn),rel_tol=1e-12)
        assert math.isclose(qq/nn,qn/nn*(qq/qn),rel_tol=1e-12)
        w.writerow([site,r,qq/nn,qq/nq,nq/nn,qn/nn,qq/qn])
    record("box",0,q["qumond"],q["newton"],n["qumond"],n["newton"])
    for key in a:
        record(*key,*(float(row[k+"_relative"]) for row in (a[key],b[key]) for k in "qn"))
PY
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 revision.txt job.sbatch split.tsv ?.tsv ?.json ?.nml ?.sha256 ?.pilot ?.rev > artifacts.sha256
echo FORCE_SPLIT_VERIFIED > COMPLETE
