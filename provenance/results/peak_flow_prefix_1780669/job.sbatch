#!/bin/bash
#SBATCH --job-name=rar-flow-prefix
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_flow_prefix_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_flow_prefix_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_flow_prefix.sbatch")
out=$base/analysis/peak_flow_prefix_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cp "$0" job.sbatch
echo "$1" > revision.txt
git -C "$repo" show "$1:provenance/tools/peak_qfixed_check.py" > original.py
# Use precisely the rank transport loop. No endpoint or completed-run claims.
grep -Fxq 'report = []' original.py
grep -Fxq 'summary["transport"] = report' original.py
{
    sed '/^from g434_qumond_parent_target/,$d' original.py
    echo 'steps = 24'
    sed -n '/^report = /,/^summary\[/p' original.py | sed '$d'
    cat <<'PY'
print(json.dumps(dict(
    steps=len(report), max_abs_residual=np.abs([r["residual"] for r in report]).max(axis=0).tolist(),
    minimum_by_stage=np.min([r["minima"] for r in report], axis=0).tolist(),
    changes=sum(r["changed"] for r in report), peak=max(r["peak"] for r in report)
), indent=2, allow_nan=False))
PY
} > transport.py
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for d in peak_qfixed_target_1780480 peak_nfixed_target_1780594;do
    mkdir "$d";cd "$d"
    src=$base/runs/$d
    cp "$src"/{effective.nml,revision.txt} .
    sha256sum "$src"/{effective.nml,ramses_final3d} > source.sha256
    for r in {0..15}; do
        awk '/^PEAK_/ {if ($3>=24) exit;print}' "$src/rank_$r.log" > "rank_$r.log"
    done
    sha256sum rank_*.log > prefix.sha256
    env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB ../transport.py > result.json
    cat result.json
    cd ..
done
sha256sum job.sbatch revision.txt *.py */{effective.nml,revision.txt,source.sha256,prefix.sha256,result.json} > artifacts.sha256
echo TRANSPORT_PREFIX_ONLY > COMPLETE
