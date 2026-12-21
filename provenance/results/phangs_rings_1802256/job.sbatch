#!/bin/bash
#SBATCH --job-name=rar-phangs-rings
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/phangs_rings_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/phangs_rings_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
tables=provenance/results/phangs_v4_annuli
src=provenance/tools
out=/gpfs/kjhan/RAR_QUMOND/analysis/phangs_rings_${SLURM_JOB_ID:?}
rev=${1:?Supply exact revision}
args=()
case ${2:-original} in
    original) ;;
    nominal-beam) args=(--nominal-beam) ;;
    *) exit 2 ;;
esac
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:$src/phangs_ring_screen.sbatch")
mkdir "$out"
cd "$out"
echo "$rev" > revision.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" "$src"/{phangs_ring_screen,vla_angst_metadata}.py "$tables"/{sources,annuli}.csv \
  provenance/results/{rar_feature_sample_20261203/centres,lvhis_inputs/positions,halogas_1762090/screen,mhongoose_centres/geometry,vla_angst_metadata/screen}.csv | tar -xf -
sha256sum "$src"/*.py "$tables"/*.csv provenance/results/{rar_feature_sample_20261203/centres,lvhis_inputs/positions,halogas_1762090/screen,mhongoose_centres/geometry,vla_angst_metadata/screen}.csv > inputs.sha256
unset PYTHONPATH PYTHONOPTIMIZE LD_LIBRARY_PATH
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
srun /home/kjhan/miniconda3/bin/python -EsB "$src"/phangs_ring_screen.py "$tables" . "${args[@]}"
if [[ ${2:-original} == nominal-beam ]]; then
    prior=provenance/results/phangs_rings_1800866
    git -C "$repo" show "$rev:$prior/matches.csv" >prior_matches.csv
    git -C "$repo" show "$rev:$prior/counts.csv" >prior_counts.csv
    /home/kjhan/miniconda3/bin/python -EsB - <<'PYTHON'
import csv
from collections import Counter
def rows(name):
    with open(name, newline="") as stream:
        return list(csv.DictReader(stream))
def keys(matches):
    return {(r["galaxy"], *(float(r[k]) for k in "abcd")) for r in matches}
matches = rows("matches.csv")
original = rows("prior_counts.csv")
counts = rows("counts.csv")
assert len(counts) == len(original) == 80
for x,y in zip(counts,original,strict=True):
    assert all(x[k]==y[k] for k in ("galaxy","n_profile","n_contiguous","n_eligible"))
    assert int(x["n_geometric"]) >= int(y["n_geometric"])
fine = [r for r in matches if float(r["circular_beam_limit_arcsec"])>=6]
assert keys(fine)==keys([r for r in rows("prior_matches.csv") if float(r["nominal_dex"])<=.03])
assert sum(int(x["n_nominal"]) for x in counts) == len(matches)
assert all(float(x["nominal_dex"])<=.03 and float(x["circular_beam_limit_arcsec"])>0 for x in matches)
print("Nominal matches at all beam widths:",len(matches),"in",len(Counter(x["galaxy"] for x in matches)),"galaxies")
PYTHON
    sha256sum prior_matches.csv prior_counts.csv >>inputs.sha256
fi
sha256sum -c --status inputs.sha256
sha256sum counts.csv matches.csv revision.txt job.sbatch inputs.sha256 > artifacts.sha256
echo COMPLETE > COMPLETE
