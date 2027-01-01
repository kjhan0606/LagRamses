#!/bin/bash
#SBATCH --job-name=rar-g451-sparc
#SBATCH --partition=debug,normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_sparc_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_sparc_%j.err
set -Eeuo pipefail
umask 077
module purge
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE LD_LIBRARY_PATH
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
project=/home/kjhan/BackUP/rar
base=/gpfs/kjhan/RAR_QUMOND
repo=$project/build/rar_qumond_amr_history_20261107
py=/home/kjhan/miniconda3/bin/python
rev=$1
if [[ $# == 2 && $2 == paired ]]; then
    [[ $rev =~ ^[a-f0-9]{40}$ && $SLURM_JOB_ID =~ ^[1-9][0-9]*$ ]]
    [[ $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 2 && $SLURM_MEM_PER_NODE == 3072 ]]
    [[ $(dirname "$0") == "$base/analysis/g451_rar_inputs_$SLURM_JOB_ID" ]]
else
    [[ $# == 1 && $rev =~ ^[a-f0-9]{40}$ && $SLURM_JOB_ID =~ ^[1-9][0-9]*$ ]]
    [[ $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 1 && $SLURM_MEM_PER_NODE == 1024 ]]
fi
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g451_sparc.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
out=$base/analysis/g451_sparc_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Existing SPARC data for the G451 projected RAR. Zero simulations, snapshots or backups.' >policy.txt
for mod in g451_sparc test_g451_sparc g451_sparc_reach test_g451_sparc_reach ramses_snapshot_units rar_zoom_matched_rar \
           rar_zoom_force_convergence ngc2403_radial_contrast; do
    show "$mod.py" >"$mod.py"
done
ln -s "$base/analysis/sparc_reconstruct_448184/candidate_rows.csv" .
ln -s "$project/data/sparc/SPARC_Lelli2016c.mrt" .
ln -s "$project/data/sparc/MassModels_Lelli2016c.mrt" .
sha256sum *.py *.mrt candidate_rows.csv policy.txt revision.txt job.sbatch >inputs.sha256
"$py" -sB -m unittest -v test_g451_sparc test_g451_sparc_reach >tests.log 2>&1 || { cat tests.log >&2; exit 1; }
"$py" -sB g451_sparc.py
"$py" -sB g451_sparc_reach.py
"$py" -IsB - <<'PY' >summary.tsv
import json
import numpy as np
r=json.load(open("reference.json"))
print("log_low","log_high","galaxies","single_branch","inclusive","common_ml","median_mid_dex",
      "q16_shape","median_shape","q84_shape","median_ml_shift_shape",sep="\t")
for row in r["intervals"]:
    s=row["strict"]
    assert len(row["strict_rows"])==s["galaxies"]>=row["common_ml05"]["galaxies"]
    assert set(row["paired_rows"])<=set(row["strict_rows"])
    assert row["inclusive"]["galaxies"] >= s["galaxies"]
    if s["galaxies"]:
        obs=np.array([p["log_obs"] for p in row["strict_rows"].values()])
        change=np.median(obs[:,0]-obs[:,-1]) - (row["empirical_log_g"][0]-row["empirical_log_g"][-1])
        np.testing.assert_allclose(s["outer_minus_inner_dex"][1],change,rtol=0,atol=1.e-13)
    alt=row["paired_ml07_minus_ml05_dex"]
    print(row["log_gbar"][0],row["log_gbar"][-1],s["galaxies"],row["unique_branch"]["galaxies"],
          row["inclusive"]["galaxies"],row["common_ml05"]["galaxies"],
          s["residual_dex"][1][1] if s["galaxies"] else None,*(s["outer_minus_inner_dex"] or [None]*3),
          alt["outer_minus_inner"][1] if alt else None,sep="\t")
PY
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 tests.log reference.json summary.tsv coverage.tsv coverage.json revision.txt job.sbatch >artifacts.sha256
sha256sum --strict --status -c artifacts.sha256
echo G451_SPARC_REFERENCE_VERIFIED >COMPLETE
